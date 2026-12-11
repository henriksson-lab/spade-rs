// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashMap;

use super::gap_dijkstra::{
    DijkstraEndsReconstructor, DijkstraGapFiller, DijkstraReturnCode, EndsClosingConfig,
    GapClosingConfig,
};
use crate::common::alignment::bwa_index::AlignmentMode;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, GraphView, VertexId};
use crate::common::assembly_graph::dijkstra::dijkstra_helper::{
    create_backward_bounded_dijkstra, create_bounded_dijkstra,
};
use crate::common::assembly_graph::paths::path_processor::{PathStorageCallback, process_paths};
use crate::common::assembly_graph::paths::path_utils::merge_sequences_view;
use crate::common::configs::aligner_config::PacbioProcessor;
use crate::common::sequence::sequence::Sequence;
use crate::common::sequence::sequence_tools::string_distance;

#[derive(Clone, Debug)]
pub struct GAlignerConfig {
    pub k: i32,
    pub path_to_graphfile: String,
    pub path_to_sequences: String,
    pub data_type: AlignmentMode,
    pub output_format: String,
    pub restore_ends: bool,
    pub pb: PacbioProcessor,
    pub gap_cfg: GapClosingConfig,
    pub ends_cfg: EndsClosingConfig,
}

impl GAlignerConfig {
    pub fn new(
        pb: PacbioProcessor,
        data_type: AlignmentMode,
        gap_cfg: GapClosingConfig,
        ends_cfg: EndsClosingConfig,
    ) -> Self {
        Self {
            pb,
            data_type,
            gap_cfg,
            ends_cfg,
            ..Self::default()
        }
    }
}

impl Default for GAlignerConfig {
    fn default() -> Self {
        Self {
            k: -1,
            path_to_graphfile: String::new(),
            path_to_sequences: String::new(),
            data_type: AlignmentMode::Default,
            output_format: "tsv".to_owned(),
            restore_ends: false,
            pb: PacbioProcessor::default(),
            gap_cfg: GapClosingConfig::default(),
            ends_cfg: EndsClosingConfig::default(),
        }
    }
}

#[derive(Debug)]
pub struct GapFillerResult {
    pub score: i32,
    pub full_intermediate_path: Vec<EdgeId>,
    pub return_code: DijkstraReturnCode,
}

impl Default for GapFillerResult {
    fn default() -> Self {
        Self {
            score: i32::MAX,
            full_intermediate_path: Vec::new(),
            return_code: DijkstraReturnCode::default(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct MappingPoint {
    pub seq_pos: usize,
    pub edge_pos: usize,
}

impl MappingPoint {
    pub fn new(seq_pos: usize, edge_pos: usize) -> Self {
        Self { seq_pos, edge_pos }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PathRange {
    pub path_start: MappingPoint,
    pub path_end: MappingPoint,
}

impl PathRange {
    pub fn new(path_start: MappingPoint, path_end: MappingPoint) -> Self {
        Self {
            path_start,
            path_end,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GraphPosition {
    pub edge_id: EdgeId,
    pub position: usize,
}

impl GraphPosition {
    pub fn new(edge_id: EdgeId, position: usize) -> Self {
        Self { edge_id, position }
    }
}

impl Default for GraphPosition {
    fn default() -> Self {
        Self::new(EdgeId::NONE, usize::MAX)
    }
}

pub struct GapFiller<'a> {
    graph: GraphView<'a>,
    config: GAlignerConfig,
}

impl<'a> GapFiller<'a> {
    pub fn new(graph: &'a Graph, config: &GAlignerConfig) -> Self {
        Self::from_view(graph.view(), config)
    }

    pub fn from_view(graph: GraphView<'a>, config: &GAlignerConfig) -> Self {
        Self {
            graph,
            config: config.clone(),
        }
    }

    fn path_to_string(&self, path: &[EdgeId]) -> String {
        let merged = merge_sequences_view(self.graph, path);
        if merged.size() == 0 {
            String::new()
        } else {
            merged
                .subseq(0, merged.size() - self.graph.k() as usize)
                .str()
        }
    }

    fn best_scored_path_dijkstra(
        &self,
        sequence: &[u8],
        start: GraphPosition,
        end: GraphPosition,
        path_max_length: i32,
        score: i32,
    ) -> GapFillerResult {
        let start_vertex = self.graph.edge_end(start.edge_id);
        let end_vertex = self.graph.edge_start(end.edge_id);
        let mut backward = create_backward_bounded_dijkstra(
            self.graph.core(),
            path_max_length as usize,
            usize::MAX,
        );
        backward.run(end_vertex);
        let mut forward =
            create_bounded_dijkstra(self.graph.core(), path_max_length as usize, usize::MAX);
        forward.run(start_vertex);
        let vertex_pathlen: HashMap<VertexId, usize> = backward
            .reached()
            .filter(|&(vertex, _)| forward.reached_vertex(vertex))
            .collect();

        let gap_cfg = &self.config.gap_cfg;
        let ed_limit = if score == i32::MAX {
            (sequence.len() as i32 / gap_cfg.max_ed_proportion)
                .max(gap_cfg.ed_lower_bound)
                .min(gap_cfg.ed_upper_bound)
        } else {
            score
        };

        let mut result = GapFillerResult::default();
        if (vertex_pathlen.is_empty()
            || sequence.len().wrapping_mul(vertex_pathlen.len()) > gap_cfg.max_gs_states)
            && start.edge_id != end.edge_id
        {
            if vertex_pathlen.is_empty() {
                result.return_code.not_connected = true;
            } else {
                result.return_code.long_gap = true;
                result.return_code.wide_gap = true;
            }
            return result;
        }

        let mut filler = DijkstraGapFiller::new(
            self.graph.core(),
            gap_cfg,
            sequence,
            start.edge_id,
            end.edge_id,
            start.position as i32,
            end.position as i32,
            ed_limit,
            &vertex_pathlen,
        );
        filler.close_gap();
        result.score = filler.edit_distance();
        result.return_code = filler.return_code();
        if result.score != i32::MAX {
            result.full_intermediate_path = filler.path();
        }
        result
    }

    fn best_scored_path_brute_force(
        &self,
        sequence: &[u8],
        start: GraphPosition,
        end: GraphPosition,
        path_min_length: i32,
        path_max_length: i32,
    ) -> GapFillerResult {
        let mut result = GapFillerResult::default();
        result.return_code.no_path = true;
        if sequence.len() > self.config.pb.max_contigs_gap_length {
            return result;
        }

        let start_vertex = self.graph.edge_end(start.edge_id);
        let end_vertex = self.graph.edge_start(end.edge_id);
        let mut callback = PathStorageCallback::new(self.graph.core());
        let status = process_paths(
            self.graph.core(),
            path_min_length as usize,
            path_max_length as usize,
            start_vertex,
            end_vertex,
            &mut callback,
            usize::MAX,
        );
        if callback.size() == 0 {
            return result;
        }

        let start_add = self
            .graph
            .edge_nucls(start.edge_id)
            .subseq(start.position, self.graph.edge_length(start.edge_id))
            .str();
        let end_add = self
            .graph
            .edge_nucls(end.edge_id)
            .subseq(0, end.position)
            .str();

        let mut best_path = None;
        for path in callback.paths() {
            let path_string = self.path_to_string(path);
            let current = format!("{start_add}{path_string}{end_add}");
            let score = string_distance(current.as_bytes(), sequence, -1);
            if score < result.score {
                result.score = score;
                best_path = Some(path);
            }
        }
        if let Some(path) = best_path {
            result.full_intermediate_path.push(start.edge_id);
            result.full_intermediate_path.extend_from_slice(path);
            result.full_intermediate_path.push(end.edge_id);
            if status == 0 {
                result.return_code = DijkstraReturnCode::default();
            }
        }
        result
    }

    pub fn run(
        &self,
        sequence: &[u8],
        start: GraphPosition,
        end: GraphPosition,
        path_min_length: i32,
        path_max_length: i32,
    ) -> GapFillerResult {
        let gap_cfg = &self.config.gap_cfg;
        let mut brute_force = self.best_scored_path_brute_force(
            sequence,
            start,
            end,
            path_min_length,
            path_max_length,
        );
        if gap_cfg.run_dijkstra && brute_force.return_code.status() != 0 {
            let dijkstra = self.best_scored_path_dijkstra(
                sequence,
                start,
                end,
                path_max_length,
                brute_force.score,
            );
            if dijkstra.return_code.status() == 0 {
                return dijkstra;
            }
        }
        if brute_force.score != i32::MAX && !gap_cfg.find_shortest_path {
            brute_force.return_code = DijkstraReturnCode::default();
        }
        brute_force
    }

    fn conjugate_position(&self, start: GraphPosition) -> GraphPosition {
        let length = self.graph.edge_length(start.edge_id) as i32;
        let position = length.min(length + self.graph.k() as i32 - start.position as i32) as usize;
        GraphPosition::new(self.graph.conjugate_edge(start.edge_id), position)
    }

    fn update_path(
        &self,
        path: &mut Vec<EdgeId>,
        mut extension: Vec<EdgeId>,
        point: MappingPoint,
        range: &mut PathRange,
        forward: bool,
        old_start: GraphPosition,
    ) {
        if forward {
            let mut end_pos = point.edge_pos;
            while end_pos < self.graph.k() as usize && extension.len() > 1 {
                extension.pop();
                end_pos += self
                    .graph
                    .edge_length(*extension.last().expect("remaining edge"));
            }
            path.extend(extension.into_iter().skip(1));
            range.path_end = MappingPoint::new(point.seq_pos, end_pos);
        } else {
            let Some(&last) = extension.last() else {
                return;
            };
            let mut start =
                self.graph.edge_length(last) as i32 + self.graph.k() as i32 - point.edge_pos as i32;
            while let Some(&edge) = extension.last() {
                let length = self.graph.edge_length(edge) as i32;
                if start <= length {
                    break;
                }
                start -= length;
                extension.pop();
            }

            let mut combined: Vec<_> = extension
                .into_iter()
                .skip(1)
                .rev()
                .map(|edge| self.graph.conjugate_edge(edge))
                .collect();
            combined.extend_from_slice(path);
            if path.len() == combined.len() && start > old_start.position as i32 {
                return;
            }
            *path = combined;
            range.path_start = MappingPoint::new(point.seq_pos, start as usize);
        }
    }

    pub fn run_ends(
        &self,
        sequence: &mut Sequence,
        start: &mut GraphPosition,
        forward: bool,
        path: &mut Vec<EdgeId>,
        range: &mut PathRange,
    ) -> GapFillerResult {
        assert!(!path.is_empty());
        let ends_cfg = &self.config.ends_cfg;
        let old_start = *start;
        if !forward {
            *sequence = sequence.reverse_complement();
            *start = self.conjugate_position(*start);
        }

        let mut result = GapFillerResult::default();
        let sequence_len = sequence.size();
        let score = (sequence_len as i32 / ends_cfg.max_ed_proportion)
            .max(ends_cfg.ed_lower_bound)
            .min(ends_cfg.ed_upper_bound)
            .min(sequence_len as i32);
        if sequence_len as i32 > ends_cfg.max_restorable_length
            && sequence_len
                > self.graph.edge_length(start.edge_id) - start.position + self.graph.k() as usize
        {
            result.return_code.long_gap = true;
            return result;
        }
        if sequence_len == 0 {
            return result;
        }

        let sequence_text = sequence.str();
        let mut algorithm = DijkstraEndsReconstructor::new(
            self.graph.core(),
            ends_cfg,
            sequence_text.as_bytes(),
            start.edge_id,
            start.position as i32,
            score,
        );
        algorithm.close_gap();
        result.return_code = algorithm.return_code();
        if algorithm.edit_distance() == i32::MAX {
            return result;
        }

        let seq_end = algorithm.seq_end_position() as usize;
        let seq_pos = if forward {
            range.path_end.seq_pos + seq_end
        } else {
            range.path_start.seq_pos - seq_end
        };
        let point = MappingPoint::new(seq_pos, algorithm.path_end_position() as usize);
        self.update_path(path, algorithm.path(), point, range, forward, old_start);
        result
    }
}
