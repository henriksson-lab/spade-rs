// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;

use crate::common::assembly_graph::{
    core::graph::EdgeId, index::edge_position_index::PositionGraph,
};

use super::superpath_index::{SuperpathIndex, find_subpath};

#[derive(Clone, Debug)]
pub struct HmmPathInfo {
    pub hmmname: String,
    pub score: f64,
    pub seq: Vec<u8>,
    pub nuc_seq: Vec<u8>,
    pub path: Vec<EdgeId>,
    pub alignment: String,
    pub label: String,
    pub pos: usize,
}

impl HmmPathInfo {
    pub fn new(
        hmmname: String,
        score: f64,
        seq: Vec<u8>,
        nuc_seq: Vec<u8>,
        path: Vec<EdgeId>,
        alignment: String,
        label: String,
        pos: usize,
    ) -> Self {
        Self {
            hmmname,
            score,
            seq,
            nuc_seq,
            path,
            alignment,
            label,
            pos,
        }
    }

    fn rounded_score(&self) -> f64 {
        (self.score * 1000.0).round() / 1000.0
    }

    pub fn compare(&self, other: &Self) -> Ordering {
        self.rounded_score()
            .total_cmp(&other.rounded_score())
            .then_with(|| self.nuc_seq.cmp(&other.nuc_seq))
            .then_with(|| self.label.cmp(&other.label))
            .then_with(|| self.path.cmp(&other.path))
    }

    fn supported_by_original_path(&self, paths: &SuperpathIndex<EdgeId>) -> bool {
        if self.label.is_empty() || self.label.starts_with("edge_") {
            return false;
        }
        self.label
            .parse::<usize>()
            .ok()
            .and_then(|id| paths.get(id))
            .is_some_and(|path| find_subpath(&self.path, path).is_some())
    }

    pub fn trim_first_edges(&mut self, graph: &PositionGraph) -> usize {
        let mut trim = 0;
        for &edge in &self.path[..self.path.len().saturating_sub(1)] {
            let length = graph.edge_length(edge);
            if self.pos < length {
                break;
            }
            self.pos -= length;
            trim += 1;
        }
        self.path.drain(..trim);
        trim
    }
}

pub fn unique_hmm_path_info(infos: &mut Vec<HmmPathInfo>, paths: &SuperpathIndex<EdgeId>) {
    infos.sort_unstable_by(|left, right| {
        right
            .rounded_score()
            .total_cmp(&left.rounded_score())
            .then_with(|| left.nuc_seq.cmp(&right.nuc_seq))
            .then_with(|| left.path.cmp(&right.path))
            .then_with(|| {
                right
                    .supported_by_original_path(paths)
                    .cmp(&left.supported_by_original_path(paths))
            })
            .then_with(|| left.label.cmp(&right.label))
    });
    infos.dedup_by(|left, right| {
        left.rounded_score() == right.rounded_score()
            && left.nuc_seq == right.nuc_seq
            && left.path == right.path
    });
}
