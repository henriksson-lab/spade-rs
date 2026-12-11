// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::{Graph, VertexId};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    IsolatedVertexCondition, VertexCondition,
};
use crate::common::assembly_graph::graph_support::parallel_processing::{
    ParallelInterestingElementFinder, PersistentAlgorithmBase, PersistentProcessingAlgorithm,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

pub struct Cleaner {
    base: PersistentProcessingAlgorithm<VertexId>,
    chunk_count: usize,
}

impl Cleaner {
    pub fn new(graph: &mut Graph, chunk_count: usize) -> Self {
        assert!(chunk_count > 0);
        Self {
            base: PersistentProcessingAlgorithm::new(graph, true, |_, _| (), true),
            chunk_count,
        }
    }

    fn process(graph: &mut Graph, vertex: VertexId) -> bool {
        if IsolatedVertexCondition.check(graph, vertex) {
            graph.delete_vertex(vertex);
            return true;
        }
        false
    }
}

impl PersistentAlgorithmBase for Cleaner {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let finder = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, vertex| IsolatedVertexCondition.check(graph, vertex),
            self.chunk_count,
        );
        self.base.run(
            graph,
            &finder,
            &mut Self::process,
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub fn clean_isolated_vertices(graph: &mut Graph, chunk_count: usize) -> usize {
    let mut cleaner = Cleaner::new(graph, chunk_count);
    let removed = cleaner.run(graph, false, 1.0);
    cleaner.base.unregister(graph);
    removed
}
