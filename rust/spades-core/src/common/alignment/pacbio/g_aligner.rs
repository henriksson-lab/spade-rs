// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use super::gap_filler::{GAlignerConfig, GapFiller, GraphPosition, MappingPoint, PathRange};
pub use super::pac_index::ColoredRange;
use super::pac_index::PacBioMappingIndex;
use super::pacbio_read_structures::QualityRange;
use crate::common::alignment::bwa_index::{AlignmentMode, GraphAligner};
use crate::common::alignment::gap_info::{GapDescription, create_gap_info_try_fix_overlap};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    TerminalVertexCondition, VertexCondition,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::configs::aligner_config::PacbioProcessor;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::range::Range;
use crate::common::sequence::sequence::Sequence;

#[derive(Default)]
pub struct OneReadMapping {
    pub edge_paths: Vec<Vec<EdgeId>>,
    pub bwa_paths: Vec<MappingPath<EdgeId>>,
    pub gaps: Vec<GapDescription>,
    pub read_ranges: Vec<PathRange>,
}

impl OneReadMapping {
    pub fn new(
        edge_paths: Vec<Vec<EdgeId>>,
        bwa_paths: Vec<MappingPath<EdgeId>>,
        gaps: Vec<GapDescription>,
        read_ranges: Vec<PathRange>,
    ) -> Self {
        Self {
            edge_paths,
            bwa_paths,
            gaps,
            read_ranges,
        }
    }
}

struct AlignedCluster {
    edges: Vec<EdgeId>,
    bwa_hits: MappingPath<EdgeId>,
    start: QualityRange,
    end: QualityRange,
    block_gap_closer: bool,
}

pub struct GAligner<'a> {
    pac_index: PacBioMappingIndex<'a>,
    graph: &'a PositionGraph,
    pb_config: PacbioProcessor,
    restore_ends: bool,
    gap_filler: GapFiller<'a>,
}

impl<'a> GAligner<'a> {
    pub fn new(
        graph: &'a Graph,
        pb_config: PacbioProcessor,
        mode: AlignmentMode,
    ) -> io::Result<Self> {
        Self::with_aligner(graph, pb_config, mode, GraphAligner::default())
    }

    pub fn with_aligner(
        graph: &'a Graph,
        pb_config: PacbioProcessor,
        mode: AlignmentMode,
        graph_aligner: GraphAligner,
    ) -> io::Result<Self> {
        Self::with_config_and_aligner(
            graph,
            &GAlignerConfig::new(pb_config, mode, Default::default(), Default::default()),
            graph_aligner,
        )
    }

    pub fn with_config(graph: &'a Graph, config: &GAlignerConfig) -> io::Result<Self> {
        Self::with_config_and_aligner(graph, config, GraphAligner::default())
    }

    pub fn with_config_and_aligner(
        graph: &'a Graph,
        config: &GAlignerConfig,
        graph_aligner: GraphAligner,
    ) -> io::Result<Self> {
        let view = graph.view();
        Ok(Self {
            pac_index: PacBioMappingIndex::with_aligner(
                view.core(),
                config.pb,
                config.data_type,
                graph_aligner,
            )?,
            graph: view.core(),
            pb_config: config.pb,
            restore_ends: config.restore_ends,
            gap_filler: GapFiller::from_view(view, config),
        })
    }

    fn fill_gaps_in_cluster(
        &self,
        cluster: &[QualityRange],
        sequence: &Sequence,
    ) -> Vec<(Vec<EdgeId>, MappingPath<EdgeId>)> {
        let mut result = Vec::new();
        let mut sorted_hits = MappingPath::default();
        let mut sorted_edges = Vec::new();
        let mut previous_edge = EdgeId::NONE;
        let mut index = 0;
        while index < cluster.len() {
            let current = &cluster[index];
            let current_edge = current.edge_id;
            let current_first = current.sorted_positions[current.first_trustable_index];
            if previous_edge != EdgeId::NONE {
                let start_vertex = self.graph.edge_end(previous_edge);
                let end_vertex = self.graph.edge_start(current_edge);
                let previous = &cluster[index - 1];
                let previous_last = previous.sorted_positions[previous.last_trustable_index];
                let read_gap_len =
                    f64::from(current_first.read_position - previous_last.read_position);
                let left_add =
                    self.graph.edge_length(previous_edge) as i32 - previous_last.edge_position;
                let stretched_len =
                    f64::from(current_first.edge_position + self.graph.master().k() as i32)
                        + f64::from(left_add) * self.pb_config.path_limit_stretching;
                if start_vertex != end_vertex || read_gap_len > stretched_len {
                    let limits = self.get_path_limits(
                        previous,
                        current,
                        current_first.edge_position,
                        left_add,
                    );
                    if limits.0 < 0 {
                        result.push((
                            std::mem::take(&mut sorted_edges),
                            std::mem::take(&mut sorted_hits),
                        ));
                        previous_edge = EdgeId::NONE;
                        continue;
                    }

                    let seq_start = previous_last.read_position as usize;
                    let seq_end =
                        current_first.read_position.max(previous_last.read_position) as usize;
                    let read_gap = sequence
                        .subseq(seq_start, seq_end.min(sequence.size()))
                        .str();
                    let gap = self.gap_filler.run(
                        read_gap.as_bytes(),
                        GraphPosition::new(previous_edge, previous_last.edge_position as usize),
                        GraphPosition::new(current_edge, current_first.edge_position as usize),
                        limits.0,
                        limits.1,
                    );
                    if gap.return_code.status() != 0 {
                        result.push((
                            std::mem::take(&mut sorted_edges),
                            std::mem::take(&mut sorted_hits),
                        ));
                        previous_edge = EdgeId::NONE;
                        continue;
                    }

                    sorted_edges.pop();
                    sorted_edges.extend(gap.full_intermediate_path);
                    sorted_edges.pop();
                }
            }

            let current_last = current.sorted_positions[current.last_trustable_index];
            sorted_edges.push(current_edge);
            sorted_hits.push_back(
                current_edge,
                MappingRange::new(
                    Range::new(
                        current_first.read_position as usize,
                        current_last.read_position as usize,
                    ),
                    Range::new(
                        current_first.edge_position as usize,
                        current_last.edge_position as usize,
                    ),
                ),
            );
            previous_edge = current_edge;
            index += 1;
        }
        if !sorted_edges.is_empty() {
            result.push((sorted_edges, sorted_hits));
        }
        result
    }

    fn get_path_limits(
        &self,
        a: &QualityRange,
        b: &QualityRange,
        start_add_len: i32,
        end_add_len: i32,
    ) -> (i32, i32) {
        let start = a.sorted_positions[a.last_trustable_index].read_position;
        let end = b.sorted_positions[b.first_trustable_index].read_position;
        let seq_len = end - start;
        let k = self.graph.master().k() as i32;
        let path_min_len =
            ((f64::from(seq_len - k) * self.pb_config.path_limit_pressing).floor() as i32).max(0);
        let path_max_len =
            (f64::from(seq_len + 2 * k) * self.pb_config.path_limit_stretching) as i32;
        if seq_len < 0 && path_max_len < 0 {
            return (-1, -1);
        }
        let add_len = start_add_len + end_add_len;
        (
            (path_min_len - add_len).max(0),
            (path_max_len - add_len).max(0),
        )
    }

    fn topology_gap(&self, first: EdgeId, second: EdgeId, oriented: bool) -> bool {
        let condition = TerminalVertexCondition;
        let result = condition.check(self.graph, self.graph.edge_end(first))
            && condition.check(self.graph, self.graph.edge_start(second));
        result
            || (!oriented
                && condition.check(self.graph, self.graph.edge_start(first))
                && condition.check(self.graph, self.graph.edge_end(second)))
    }

    pub fn get_read_alignment(&self, read: &SingleRead) -> OneReadMapping {
        let mut paths = self.pac_index.get_chaining_paths(read);
        let sequence = read.sequence(false);
        let mut clusters = Vec::new();
        for path in &mut paths {
            self.process_cluster(&sequence, path, &mut clusters);
        }

        let mut max_path = 0;
        let mut max_path_index = 0;
        for (index, cluster) in clusters.iter().enumerate() {
            let (_, first) = cluster.bwa_hits.front().expect("mapped cluster start");
            let (_, last) = cluster.bwa_hits.back().expect("mapped cluster end");
            let length = last
                .initial_range
                .end_pos
                .wrapping_sub(first.initial_range.start_pos) as i32;
            if length > max_path {
                max_path = length;
                max_path_index = index;
            }
        }

        let min_length_for_extension = 500.min(sequence.size() as i32 / 2);
        let mut read_ranges = Vec::with_capacity(clusters.len());
        for index in 0..clusters.len() {
            let (_, first) = clusters[index]
                .bwa_hits
                .front()
                .expect("mapped cluster start");
            let (_, last) = clusters[index].bwa_hits.back().expect("mapped cluster end");
            let mut range = PathRange::new(
                MappingPoint::new(first.initial_range.start_pos, first.mapped_range.start_pos),
                MappingPoint::new(last.initial_range.end_pos, last.mapped_range.end_pos),
            );
            if self.restore_ends
                && index == max_path_index
                && (clusters.len() == 1 || max_path > min_length_for_extension)
            {
                let mut status = self.restore_ends_f(
                    &sequence,
                    sequence.size(),
                    &mut clusters[index].edges,
                    &mut range,
                );
                for j in (index + 1..clusters.len()).rev() {
                    if status == 0 {
                        break;
                    }
                    let (_, next) = clusters[j].bwa_hits.front().expect("mapped cluster start");
                    let end = next.initial_range.start_pos;
                    if end > range.path_end.seq_pos {
                        status = self.restore_ends_f(
                            &sequence,
                            end,
                            &mut clusters[index].edges,
                            &mut range,
                        );
                    }
                }
                status = self.restore_ends_b(&sequence, 0, &mut clusters[index].edges, &mut range);
                for j in 0..index {
                    if status == 0 {
                        break;
                    }
                    let (_, previous) = clusters[j].bwa_hits.back().expect("mapped cluster end");
                    let start = previous.initial_range.end_pos;
                    if start < range.path_start.seq_pos {
                        status = self.restore_ends_b(
                            &sequence,
                            start,
                            &mut clusters[index].edges,
                            &mut range,
                        );
                    }
                }
            }
            read_ranges.push(range);
        }

        self.add_gap_descriptions(clusters, read_ranges, &sequence)
    }

    fn restore_ends_b(
        &self,
        sequence: &Sequence,
        start: usize,
        edges: &mut Vec<EdgeId>,
        range: &mut PathRange,
    ) -> u32 {
        let mut position = GraphPosition::new(edges[0], range.path_start.edge_pos);
        let mut segment = sequence.subseq(start, range.path_start.seq_pos);
        self.gap_filler
            .run_ends(&mut segment, &mut position, false, edges, range)
            .return_code
            .status()
    }

    fn restore_ends_f(
        &self,
        sequence: &Sequence,
        end: usize,
        edges: &mut Vec<EdgeId>,
        range: &mut PathRange,
    ) -> u32 {
        let last = *edges.last().expect("mapped cluster");
        let mut position = GraphPosition::new(last, range.path_end.edge_pos);
        let mut segment = sequence.subseq(range.path_end.seq_pos, end);
        self.gap_filler
            .run_ends(&mut segment, &mut position, true, edges, range)
            .return_code
            .status()
    }

    fn process_cluster(
        &self,
        sequence: &Sequence,
        cluster: &mut [QualityRange],
        result: &mut Vec<AlignedCluster>,
    ) {
        assert!(!cluster.is_empty());
        cluster.sort_by_key(|range| range.average_read_position);
        let start = &cluster[0];
        let end = &cluster[cluster.len() - 1];
        for (edges, bwa_hits) in self.fill_gaps_in_cluster(cluster, sequence) {
            if !edges.is_empty() {
                result.push(AlignedCluster {
                    edges,
                    bwa_hits,
                    start: start.clone(),
                    end: end.clone(),
                    block_gap_closer: true,
                });
            }
        }
        if let Some(last) = result.last_mut() {
            last.block_gap_closer = false;
        }
    }

    fn add_gap_descriptions(
        &self,
        clusters: Vec<AlignedCluster>,
        read_ranges: Vec<PathRange>,
        sequence: &Sequence,
    ) -> OneReadMapping {
        let mut gaps = Vec::new();
        for adjacent in clusters.windows(2) {
            let before = &adjacent[0];
            let after = &adjacent[1];
            if before.block_gap_closer {
                continue;
            }

            let before_gap = *before.edges.last().expect("mapped cluster");
            let after_gap = after.edges[0];
            if before_gap == after_gap
                || before_gap == self.graph.conjugate_edge(after_gap)
                || !self.topology_gap(before_gap, after_gap, true)
                || !after.start.can_follow(&before.end)
            {
                continue;
            }

            let left = before.end.sorted_positions[before.end.last_trustable_index];
            let right = after.start.sorted_positions[after.start.first_trustable_index];
            let gap = create_gap_info_try_fix_overlap(
                self.graph,
                sequence,
                left.read_position as usize + self.graph.master().k() as usize,
                right.read_position as usize,
                before.end.edge_id,
                left.edge_position as usize,
                after.start.edge_id,
                right.edge_position as usize,
            );
            if gap != GapDescription::default() {
                gaps.push(gap);
            }
        }

        let (edge_paths, bwa_paths) = clusters
            .into_iter()
            .map(|cluster| (cluster.edges, cluster.bwa_hits))
            .unzip();
        OneReadMapping::new(edge_paths, bwa_paths, gaps, read_ranges)
    }
}
