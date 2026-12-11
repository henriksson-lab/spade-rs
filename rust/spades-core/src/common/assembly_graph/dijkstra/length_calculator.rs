// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};

pub trait EdgeLength<G> {
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize;
}

pub struct LengthCalculator;

impl<G: GraphStatistics<EdgeId = EdgeId>> EdgeLength<G> for LengthCalculator {
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        graph.length(edge)
    }
}

pub struct ComponentLenCalculator<'a> {
    component: &'a BTreeSet<EdgeId>,
}

impl<'a> ComponentLenCalculator<'a> {
    pub fn new(component: &'a BTreeSet<EdgeId>) -> Self {
        Self { component }
    }
}

impl<G: GraphStatistics<EdgeId = EdgeId>> EdgeLength<G> for ComponentLenCalculator<'_> {
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        if self.component.contains(&edge) {
            0
        } else {
            graph.length(edge)
        }
    }
}

pub struct BoundedEdgeLenCalculator {
    bound: usize,
}

impl BoundedEdgeLenCalculator {
    pub fn new(bound: usize) -> Self {
        Self { bound }
    }
}

impl<G: GraphStatistics<EdgeId = EdgeId>> EdgeLength<G> for BoundedEdgeLenCalculator {
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        usize::from(graph.length(edge) > self.bound)
    }
}

pub struct AlongPathLengthCalculator {
    vertex_path: BTreeSet<VertexId>,
}

impl AlongPathLengthCalculator {
    pub fn new<G: GraphStatistics<EdgeId = EdgeId, VertexId = VertexId>>(
        graph: &G,
        edge_path: &[EdgeId],
        _bound: usize,
    ) -> Self {
        Self {
            vertex_path: Self::collect_vertices(graph, edge_path),
        }
    }

    fn collect_vertices<G: GraphStatistics<EdgeId = EdgeId, VertexId = VertexId>>(
        graph: &G,
        edge_path: &[EdgeId],
    ) -> BTreeSet<VertexId> {
        edge_path
            .iter()
            .flat_map(|&edge| [graph.edge_start(edge), graph.edge_end(edge)])
            .collect()
    }
}

impl<G: GraphStatistics<EdgeId = EdgeId, VertexId = VertexId>> EdgeLength<G>
    for AlongPathLengthCalculator
{
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        if self.vertex_path.contains(&graph.edge_start(edge))
            && self.vertex_path.contains(&graph.edge_end(edge))
        {
            return (graph.length(edge) as i32).min(200) as usize;
        }
        graph.length(edge)
    }
}

pub struct PathIgnoringLengthCalculator {
    path: BTreeSet<EdgeId>,
}

impl PathIgnoringLengthCalculator {
    pub fn new(edge_path: &[EdgeId]) -> Self {
        Self {
            path: edge_path.iter().copied().collect(),
        }
    }
}

impl<G: GraphStatistics<EdgeId = EdgeId>> EdgeLength<G> for PathIgnoringLengthCalculator {
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        if self.path.contains(&edge) {
            0
        } else {
            graph.length(edge)
        }
    }
}
