// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    CompressCondition, VertexCondition,
};
use crate::common::assembly_graph::graph_support::parallel_processing::{
    ParallelChunks, ParallelInterestingElementFinder, PersistentAlgorithmBase,
    PersistentProcessingAlgorithm,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

/// Compresses an entire unbranching chain in a single merge.
pub struct Compressor {
    safe_merging: bool,
}

impl Compressor {
    pub fn new(safe_merging: bool) -> Self {
        Self { safe_merging }
    }

    fn go_unique_way_forward(graph: &PositionGraph, edge: &mut EdgeId) -> bool {
        let vertex = graph.edge_end(*edge);
        if !graph.check_unique_outgoing_edge(vertex) || !graph.check_unique_incoming_edge(vertex) {
            return false;
        }
        *edge = graph.get_unique_outgoing_edge(vertex);
        true
    }

    fn go_unique_way_backward(graph: &PositionGraph, edge: &mut EdgeId) -> bool {
        let vertex = graph.edge_start(*edge);
        if !graph.check_unique_outgoing_edge(vertex) || !graph.check_unique_incoming_edge(vertex) {
            return false;
        }
        *edge = graph.get_unique_incoming_edge(vertex);
        true
    }

    fn compress_without_checks(&self, graph: &mut Graph, vertex: VertexId) -> EdgeId {
        let mut edge = graph.get_unique_outgoing_edge(vertex);
        let start_edge = edge;
        while Self::go_unique_way_backward(graph, &mut edge)
            && edge != start_edge
            && !graph.related_vertices(graph.edge_start(edge), graph.edge_end(edge))
        {}

        let start_edge = edge;
        let mut merge_list = Vec::new();
        loop {
            merge_list.push(edge);
            if !Self::go_unique_way_forward(graph, &mut edge)
                || edge == start_edge
                || graph.related_vertices(graph.edge_start(edge), graph.edge_end(edge))
            {
                break;
            }
        }
        graph.merge_path(&merge_list, self.safe_merging, Vec::new())
    }

    pub fn compress_vertex(&self, graph: &mut Graph, vertex: VertexId) -> bool {
        self.compress_vertex_edge_id(graph, vertex) != EdgeId::NONE
    }

    pub fn compress_vertex_edge_id(&self, graph: &mut Graph, vertex: VertexId) -> EdgeId {
        if !CompressCondition.check(graph, vertex) {
            return EdgeId::NONE;
        }
        self.compress_without_checks(graph, vertex)
    }
}

pub struct CompressingProcessor {
    base: PersistentProcessingAlgorithm<VertexId>,
    compressor: Compressor,
    chunks: ParallelChunks,
}

impl CompressingProcessor {
    pub fn new(graph: &mut Graph, chunks: impl Into<ParallelChunks>, safe_merging: bool) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(graph, true, |_, _| (), true),
            compressor: Compressor::new(safe_merging),
            chunks,
        }
    }
}

impl PersistentAlgorithmBase for CompressingProcessor {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let finder = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, vertex| CompressCondition.check(graph, vertex),
            self.chunks,
        );
        self.base.run(
            graph,
            &finder,
            &mut |graph: &mut Graph, vertex| self.compressor.compress_vertex(graph, vertex),
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub fn compress_all_vertices(
    graph: &mut Graph,
    chunks: impl Into<ParallelChunks>,
    safe_merging: bool,
) -> usize {
    let mut compressor = CompressingProcessor::new(graph, chunks, safe_merging);
    let compressed = compressor.run(graph, false, 1.0);
    compressor.base.unregister(graph);
    compressed
}
