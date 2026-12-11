// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::Arc;

use crate::common::assembly_graph::{
    core::graph::EdgeId,
    paths::{
        bidirectional_path::{BidirectionalPath, PathGraph},
        bidirectional_path_container::PathContainer,
    },
};
use crate::common::utils::perf::serial_time_trace::scope;

use super::overlap_remover::{OverlapRemover, PathSplitter};
use super::path_deduplicator::PathDeduplicator;
use super::path_extender::CompositeExtender;
use super::pe_utils::GraphCoverageMap;

pub fn deduplicate(
    graph: &PathGraph,
    paths: &mut PathContainer,
    coverage: &GraphCoverageMap,
    min_edge_len: usize,
    max_path_diff: usize,
    equal_only: bool,
) {
    let _scope = scope("DeduplicatePaths", "");
    PathDeduplicator::new(
        graph,
        paths,
        coverage,
        min_edge_len,
        max_path_diff,
        equal_only,
    )
    .deduplicate();
    paths.filter_empty_paths();
}

fn in_two_edge_cycle(edge: EdgeId, graph: &PathGraph) -> bool {
    let vertex = graph.edge_end(edge);
    let outgoing = graph.outgoing_edge_count(vertex);
    // Long edges with coverage one may still seed a path.
    outgoing >= 1
        && (graph.edge_length(edge) < 1000 || outgoing > 1)
        && graph
            .outgoing_edges(vertex)
            .any(|next| graph.edge_start(edge) == graph.edge_end(next))
}

pub struct PathExtendResolver<'g> {
    graph: &'g PathGraph,
}

impl<'g> PathExtendResolver<'g> {
    pub fn new(graph: &'g PathGraph) -> Self {
        Self { graph }
    }

    pub fn make_simple_seeds(&self) -> PathContainer {
        let _scope = scope("PEResolver::MakeSimpleSeeds", "");
        let graph = self.graph;
        let mut edges = PathContainer::new();
        for edge in graph.canonical_edges() {
            if edge.is_valid() && !in_two_edge_cycle(edge, graph) {
                edges.create(graph, BidirectionalPath::from_edge(graph, edge));
            }
        }
        edges
    }

    pub fn extend_seeds(
        &self,
        seeds: &PathContainer,
        extender: &mut CompositeExtender<'_>,
    ) -> PathContainer {
        let _scope = scope("PEResolver::ExtendSeeds", "");
        let mut paths = PathContainer::new();
        extender.grow_all(seeds, &mut paths);
        paths
    }

    /// Removes repeated overlap pieces after path-level deduplication.
    pub fn remove_overlaps(
        &self,
        paths: &mut PathContainer,
        coverage: &Arc<GraphCoverageMap>,
        min_edge_len: usize,
        max_path_diff: usize,
        end_start_only: bool,
        cut_all: bool,
    ) {
        let _scope = scope("PEResolver::RemoveOverlaps", "");
        if !cut_all {
            paths.sort_by_length(false);
        }
        let splits = {
            let mut remover =
                OverlapRemover::new(self.graph, paths, coverage, min_edge_len, max_path_diff);
            remover.mark_overlaps(end_start_only, !cut_all);
            remover.into_overlaps()
        };
        PathSplitter::new(self.graph, &splits, paths, coverage).split();
        deduplicate(
            self.graph,
            paths,
            coverage,
            min_edge_len,
            max_path_diff,
            false,
        );
    }

    pub fn add_uncovered_edges(&self, paths: &mut PathContainer, coverage: &Arc<GraphCoverageMap>) {
        let _scope = scope("PEResolver::AddUncoveredEdges", "");
        let graph = self.graph;
        for edge in graph.canonical_edges() {
            if !coverage.is_covered(edge) {
                let pair = paths.create_pair(graph, BidirectionalPath::from_edge(graph, edge));
                coverage.subscribe_pair(pair);
            }
        }
    }
}
