// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::paths::{
    bidirectional_path::{BidirectionalPath, PathGraph},
    bidirectional_path_container::PathContainer,
};

use super::overlap_remover::OverlapFindingHelper;
use super::pe_utils::GraphCoverageMap;

pub struct PathDeduplicator<'a> {
    graph: &'a PathGraph,
    paths: &'a PathContainer,
    equal_only: bool,
    helper: OverlapFindingHelper<'a>,
}

impl<'a> PathDeduplicator<'a> {
    pub fn new(
        graph: &'a PathGraph,
        paths: &'a PathContainer,
        coverage: &'a GraphCoverageMap,
        min_edge_len: usize,
        max_diff: usize,
        equal_only: bool,
    ) -> Self {
        Self {
            graph,
            paths,
            equal_only,
            helper: OverlapFindingHelper::new(graph, coverage, min_edge_len, max_diff),
        }
    }

    fn is_redundant(&self, path: &BidirectionalPath) -> bool {
        let conjugate_id = path
            .get_conj_path()
            .expect("container owns conjugate path")
            .get_id();
        self.helper
            .find_candidate_paths(path)
            .iter()
            .any(|candidate| {
                if candidate.get_id() == path.get_id() || candidate.get_id() == conjugate_id {
                    return false;
                }
                if self.equal_only {
                    self.helper.is_equal(path, candidate)
                } else {
                    self.helper.is_subpath(path, candidate)
                }
            })
    }

    pub fn deduplicate(&self) {
        for (path, _) in self.paths {
            if self.is_redundant(path) {
                path.clear(self.graph);
            }
        }
    }
}
