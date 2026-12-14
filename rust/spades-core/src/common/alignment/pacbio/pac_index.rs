// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io;
use std::sync::RwLock;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::pacbio_read_structures::{InvalidColors, MappingInstance, QualityRange};
use crate::common::alignment::bwa_index::{AlignmentMode, GraphAligner, RetainAlignments};
use crate::common::alignment::bwa_sequence_mapper::BwaReadMapper;
use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::dijkstra::dijkstra_helper::{
    create_bounded_dijkstra, create_unoriented_bounded_dijkstra,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::configs::aligner_config::PacbioProcessor;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::math::xmath;

pub type RangeSet = BTreeSet<QualityRange>;
pub type ColoredRange = (QualityRange, i32);

pub struct PacBioMappingIndex<'a> {
    graph: &'a PositionGraph,
    distance_cache: RwLock<BTreeMap<(VertexId, VertexId), usize>>,
    rna_filtering_count: AtomicUsize,
    pb_config: PacbioProcessor,
    bwa_mapper: BwaReadMapper<'a>,
}

impl<'a> PacBioMappingIndex<'a> {
    const SHORT_SPURIOUS_LENGTH: usize = 500;
    const SIMILARITY_LENGTH: i32 = 200;
    const DISTANT_IN_GRAPH: usize = 1000;
    const MAX_VERTICES_IN_DIJKSTRA_FILTERING: usize = 500;

    pub fn new(
        graph: &'a PositionGraph,
        pb_config: PacbioProcessor,
        mode: AlignmentMode,
    ) -> io::Result<Self> {
        Self::with_aligner(graph, pb_config, mode, GraphAligner::default())
    }

    pub fn with_aligner(
        graph: &'a PositionGraph,
        pb_config: PacbioProcessor,
        mode: AlignmentMode,
        graph_aligner: GraphAligner,
    ) -> io::Result<Self> {
        Ok(Self {
            graph,
            distance_cache: RwLock::new(BTreeMap::new()),
            rna_filtering_count: AtomicUsize::new(0),
            pb_config,
            bwa_mapper: BwaReadMapper::with_aligner(
                graph,
                mode,
                RetainAlignments::Default,
                graph_aligner,
            )?,
        })
    }

    pub fn rna_filtering_count(&self) -> usize {
        self.rna_filtering_count.load(Ordering::Relaxed)
    }

    pub fn get_chaining_paths(&self, read: &SingleRead) -> Vec<Vec<QualityRange>> {
        let mut ranged_colors = self.get_ranged_colors(read);
        let mut result = Vec::new();
        for index in 0..ranged_colors.len() {
            let color = ranged_colors[index].1;
            if color == InvalidColors::DeletedColor as i32 {
                continue;
            }

            let mut path = Vec::new();
            for (range, other_color) in &mut ranged_colors {
                if *other_color == color {
                    path.push(range.clone());
                    *other_color = InvalidColors::DeletedColor as i32;
                }
            }

            let mut start = 0;
            for i in 0..path.len() {
                let next = i + 1;
                if next == path.len() || !self.is_consistent(&path[i], &path[next]) {
                    result.push(path[start..next].to_vec());
                    start = next;
                }
            }
        }
        result
    }

    fn similar(&self, a: MappingInstance, b: MappingInstance, a_len: i32, b_len: i32) -> bool {
        if b.read_position < a.read_position {
            return self.similar(b, a, b_len, a_len);
        }

        let edge_diff = b.edge_position - a.edge_position;
        let read_diff = b.read_position - a.read_position;
        if read_diff == 0 {
            return edge_diff.abs() < 2;
        }
        let cutoff = self.pb_config.compression_cutoff;
        (f64::from(edge_diff) >= f64::from(read_diff) * cutoff
            && f64::from(edge_diff) * cutoff <= f64::from(read_diff))
            || (a_len > Self::SIMILARITY_LENGTH
                && b_len > Self::SIMILARITY_LENGTH
                && read_diff < a_len + b_len
                && edge_diff < a_len + b_len)
    }

    fn similar_in_graph(&self, a: MappingInstance, b: MappingInstance, shift: i32) -> bool {
        if b.read_position + shift < a.read_position {
            return self.similar_in_graph(b, a, -shift);
        }

        let edge_diff = b.edge_position + shift - a.edge_position;
        let read_diff = b.read_position - a.read_position;
        if read_diff == 0 {
            return edge_diff.abs() < 2;
        }
        f64::from(edge_diff) * self.pb_config.compression_cutoff <= f64::from(read_diff.max(3))
    }

    fn get_bwa_clusters(&self, read: &SingleRead) -> RangeSet {
        let mut result = RangeSet::new();
        let sequence = read.sequence(false);
        if sequence.size() < self.graph.master().k() as usize {
            return result;
        }
        let mapped = self.bwa_mapper.map_sequence(&sequence, false);
        let mapped = self.filter_spurious_alignments(&mapped, sequence.size());
        let mapped = self.filter_short_alignments(&mapped);
        for (edge, range) in mapped.iter() {
            let initial = range.initial_range;
            let mapped = range.mapped_range;
            if mapped.start_pos >= mapped.end_pos || initial.start_pos >= initial.end_pos {
                continue;
            }
            result.insert(QualityRange::new(
                edge,
                mapped.start_pos,
                mapped.end_pos,
                initial.start_pos,
                initial.end_pos,
                range.quality,
            ));
        }
        result
    }

    fn undirected_close_in_graph(&self, first: EdgeId, second: EdgeId) -> bool {
        let first = [self.graph.edge_start(first), self.graph.edge_end(first)];
        let second = [self.graph.edge_start(second), self.graph.edge_end(second)];
        let mut result = Self::DISTANT_IN_GRAPH;
        for start in first {
            let mut dijkstra = create_unoriented_bounded_dijkstra(
                self.graph,
                Self::DISTANT_IN_GRAPH,
                Self::MAX_VERTICES_IN_DIJKSTRA_FILTERING,
            );
            dijkstra.run(start);
            for end in second {
                if dijkstra.distance_counted(end) {
                    result = result.min(dijkstra.get_distance(end));
                }
            }
        }
        result < Self::DISTANT_IN_GRAPH
    }

    fn filter_short_alignments(&self, mapping: &MappingPath<EdgeId>) -> MappingPath<EdgeId> {
        let mut result = MappingPath::default();
        for (i, (edge, range)) in mapping.iter().enumerate() {
            let initial = range.initial_range;
            let read_len = initial.size();
            if read_len <= self.pb_config.internal_length_cutoff {
                continue;
            }

            let mut limits = Vec::new();
            for (j, (other_edge, other)) in mapping.iter().enumerate() {
                if i == j
                    || !initial.intersect(&other.initial_range)
                    || !(range.quality * 0.7 < other.quality)
                {
                    continue;
                }
                if self.pb_config.rna_filtering && !self.undirected_close_in_graph(edge, other_edge)
                {
                    self.rna_filtering_count.fetch_add(1, Ordering::Relaxed);
                    continue;
                }
                let pos_start =
                    initial.start_pos.max(other.initial_range.start_pos) - initial.start_pos;
                let pos_end = initial.end_pos.min(other.initial_range.end_pos) - initial.start_pos;
                limits.push((pos_start, 1));
                limits.push((pos_end, -1));
            }

            limits.sort_unstable();
            let mut current_cover = 0;
            let mut covered_layers = 0;
            let mut previous_position = 0;
            for (position, layers) in limits {
                if covered_layers > 0 {
                    current_cover += position - previous_position;
                }
                covered_layers += layers;
                previous_position = position;
            }
            if current_cover * 2 < read_len {
                result.push_back(edge, range);
            }
        }

        if result.empty() {
            let mut best = None;
            let mut best_score = 0.0;
            for (edge, range) in mapping.iter() {
                let score = range.initial_range.size() as f64 * range.quality;
                if best.is_none() || score > best_score {
                    best = Some((edge, range));
                    best_score = score;
                }
            }
            if let Some((edge, range)) = best {
                result.push_back(edge, range);
            }
        }
        result
    }

    fn filter_spurious_alignments(
        &self,
        mapping: &MappingPath<EdgeId>,
        seq_len: usize,
    ) -> MappingPath<EdgeId> {
        let mut result = MappingPath::default();
        let k = self.graph.master().k() as usize;
        for (edge, range) in mapping.iter() {
            let initial = range.initial_range;
            let mapped = range.mapped_range;
            let expected_left = initial.start_pos.min(mapped.start_pos);
            let expected_right = seq_len
                .wrapping_sub(initial.end_pos)
                .wrapping_sub(k)
                .min(self.graph.edge_length(edge).wrapping_sub(mapped.end_pos));
            let read_len = initial.size();
            if read_len < Self::SHORT_SPURIOUS_LENGTH
                && (read_len + k).wrapping_mul(2) < expected_left.wrapping_add(expected_right)
            {
                continue;
            }
            result.push_back(edge, range);
        }
        result
    }

    fn fill_connections_table(&self, ranges: &[QualityRange]) -> Vec<Vec<bool>> {
        let mut table = vec![vec![false; ranges.len()]; ranges.len()];
        for (i, first) in ranges.iter().enumerate() {
            for (j, second) in ranges.iter().enumerate().skip(i + 1) {
                table[i][j] = self.is_consistent(first, second);
            }
        }
        table
    }

    pub fn debug_empty_best_scored_path(
        &self,
        start: VertexId,
        end: VertexId,
        previous_edge: EdgeId,
        current_edge: EdgeId,
        previous_last_position: usize,
        current_first_position: usize,
        sequence_len: i32,
    ) -> String {
        let distance = self.get_distance(start, end, false);
        format!(
            "Tangled region between edges {previous_edge} {current_edge} is not closed, additions from edges: {} {} and seq {sequence_len} and shortest path {distance}",
            self.graph.edge_length(previous_edge) as i32 - previous_last_position as i32,
            current_first_position as i32,
        )
    }

    fn get_ranged_colors(&self, read: &SingleRead) -> Vec<ColoredRange> {
        let ranges: Vec<_> = self.get_bwa_clusters(read).into_iter().collect();
        let undefined_color = InvalidColors::UndefColor as i32;
        let deleted_color = InvalidColors::DeletedColor as i32;
        let mut colors = vec![undefined_color; ranges.len()];
        let cluster_sizes: Vec<_> = ranges
            .iter()
            .map(|range| f64::from(range.size) * range.quality)
            .collect();
        let table = self.fill_connections_table(&ranges);
        let mut maximum = vec![0.0; ranges.len()];
        let mut previous = vec![None; ranges.len()];

        loop {
            maximum.fill(0.0);
            previous.fill(None);
            for i in 0..ranges.len() {
                if colors[i] != undefined_color {
                    continue;
                }
                maximum[i] = cluster_sizes[i];
                for j in 0..i {
                    if colors[j] == undefined_color
                        && table[j][i]
                        && xmath::ls(maximum[i], cluster_sizes[i] + maximum[j])
                    {
                        maximum[i] = maximum[j] + cluster_sizes[i];
                        previous[i] = Some(j);
                    }
                }
            }

            let mut best = None;
            let mut best_size = 0.0;
            for (index, &size) in maximum.iter().enumerate() {
                if xmath::gr(size, best_size) {
                    best_size = size;
                    best = Some(index);
                }
            }
            let Some(best) = best else {
                break;
            };

            let color = best as i32;
            colors[best] = color;
            let mut index = best;
            let mut cutoff = best;
            while let Some(prev) = previous[index] {
                cutoff = index;
                index = prev;
                colors[index] = color;
            }
            for color in &mut colors[cutoff..=best] {
                if *color == undefined_color {
                    *color = deleted_color;
                }
            }
        }
        ranges.into_iter().zip(colors).collect()
    }

    fn get_distance(&self, start: VertexId, end: VertexId, update_cache: bool) -> usize {
        let key = (start, end);
        if let Some(&distance) = self
            .distance_cache
            .read()
            .expect("distance cache is available")
            .get(&key)
        {
            return distance;
        }

        let mut dijkstra = create_bounded_dijkstra(
            self.graph,
            self.pb_config.max_path_in_dijkstra,
            self.pb_config.max_vertex_in_dijkstra,
        );
        dijkstra.run(start);
        let distance = if dijkstra.distance_counted(end) {
            dijkstra.get_distance(end)
        } else {
            usize::MAX
        };
        if update_cache {
            self.distance_cache
                .write()
                .expect("distance cache is available")
                .entry(key)
                .or_insert(distance);
        }
        distance
    }

    fn is_consistent(&self, a: &QualityRange, b: &QualityRange) -> bool {
        let a_first = a.sorted_positions[0];
        let a_last = a.sorted_positions[1];
        let b_first = b.sorted_positions[0];
        let b_last = b.sorted_positions[1];
        let a_len = a_last.read_position - a_first.read_position;
        let b_len = b_last.read_position - b_first.read_position;
        if a.edge_id == b.edge_id && self.similar(a_last, b_first, a_len, b_len) {
            return true;
        }

        if a.sorted_positions[a.last_trustable_index].read_position
            + (self.pb_config.max_path_in_dijkstra as i32)
            < b.sorted_positions[b.first_trustable_index].read_position
        {
            return false;
        }
        let distance = self.get_distance(
            self.graph.edge_end(a.edge_id),
            self.graph.edge_start(b.edge_id),
            true,
        );
        if distance == usize::MAX {
            return false;
        }
        let shift = distance.wrapping_add(self.graph.edge_length(a.edge_id)) as i32;
        if self.similar_in_graph(a_last, b_first, shift) {
            return true;
        }

        let k = self.graph.master().k() as i32;
        -a_last.edge_position + shift + b_first.edge_position
            <= b_first.read_position - a_last.read_position + 2 * k
            && self.pb_config.internal_length_cutoff > 2 * k as usize
    }
}
