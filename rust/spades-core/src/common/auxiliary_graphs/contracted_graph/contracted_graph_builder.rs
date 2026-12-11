// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};

use crate::common::{
    adt::concurrent_dsu::ConcurrentDsu,
    assembly_graph::core::graph::{EdgeId, Graph, VertexId},
};

use super::{
    super::scaffold_graph::scaffold_vertex::ScaffoldVertex, contracted_graph::ContractedGraph,
};

struct ContractedGraphParts {
    long_edges: Vec<ScaffoldVertex>,
    vertex_to_capacity: BTreeMap<VertexId, usize>,
    vertex_to_root: BTreeMap<VertexId, VertexId>,
}

pub struct DbgContractedGraphFactory<'g, P> {
    graph: &'g Graph,
    edge_predicate: P,
}

impl<'g, P: Fn(EdgeId) -> bool> DbgContractedGraphFactory<'g, P> {
    pub fn new(graph: &'g Graph, edge_predicate: P) -> Self {
        Self {
            graph,
            edge_predicate,
        }
    }

    pub fn construct(&self) -> ContractedGraph<'g> {
        self.construct_from_parts(self.construct_parts())
    }

    fn construct_from_parts(&self, parts: ContractedGraphParts) -> ContractedGraph<'g> {
        let mut result = ContractedGraph::new(self.graph);
        for &root in parts.vertex_to_root.values() {
            result.insert_vertex(root);
        }
        for edge in parts.long_edges {
            let start = parts.vertex_to_root[&edge.get_start_graph_vertex(self.graph)];
            let end = parts.vertex_to_root[&edge.get_end_graph_vertex(self.graph)];
            result.insert_edge(start, end, edge);
        }
        for (vertex, capacity) in parts.vertex_to_capacity {
            result.insert_capacity(vertex, capacity);
        }
        result
    }

    fn construct_parts(&self) -> ContractedGraphParts {
        let vertices: Vec<_> = self.graph.vertices().collect();
        let indices: BTreeMap<_, _> = vertices
            .iter()
            .enumerate()
            .map(|(index, &vertex)| (vertex, index))
            .collect();
        let dsu = ConcurrentDsu::new(vertices.len());
        let mut long_edges = Vec::new();
        let mut capacity = vec![0; vertices.len()];
        for edge in self.graph.edges() {
            self.process_edge(&dsu, &indices, &mut capacity, &mut long_edges, edge);
        }
        let vertex_to_root = vertices
            .iter()
            .enumerate()
            .map(|(index, &vertex)| (vertex, vertices[dsu.find_set(index)]))
            .collect();
        ContractedGraphParts {
            long_edges,
            vertex_to_capacity: vertices.into_iter().zip(capacity).collect(),
            vertex_to_root,
        }
    }

    fn process_edge(
        &self,
        dsu: &ConcurrentDsu,
        indices: &BTreeMap<VertexId, usize>,
        capacity: &mut [usize],
        long_edges: &mut Vec<ScaffoldVertex>,
        edge: EdgeId,
    ) {
        let graph = self.graph;
        let start = dsu.find_set(indices[&graph.edge_start(edge)]);
        let end = dsu.find_set(indices[&graph.edge_end(edge)]);
        if (self.edge_predicate)(edge) {
            long_edges.push(edge.into());
        } else if start == end {
            capacity[start] += graph.edge_length(edge);
        } else {
            // The upstream capacity calculation takes both contributions from the start root.
            let combined = 2 * capacity[start] + graph.edge_length(edge);
            dsu.unite(start, end);
            capacity[dsu.find_set(start)] = combined;
        }
    }
}

pub struct SubgraphContractedGraphFactory<'a, 'g> {
    other: &'a ContractedGraph<'g>,
    vertices: &'a BTreeSet<VertexId>,
}

impl<'a, 'g> SubgraphContractedGraphFactory<'a, 'g> {
    pub fn new(other: &'a ContractedGraph<'g>, vertices: &'a BTreeSet<VertexId>) -> Self {
        Self { other, vertices }
    }

    pub fn construct(&self) -> ContractedGraph<'g> {
        let mut result = ContractedGraph::new(self.other.get_assembly_graph());
        for &vertex in self.vertices {
            assert!(self.other.contains_vertex(vertex));
            result.insert_vertex(vertex);
        }
        for &vertex in self.vertices {
            for (next, edges) in self.other.outgoing_entries(vertex) {
                if self.vertices.contains(&next) {
                    for edge in edges {
                        result.insert_edge(vertex, next, edge.clone());
                    }
                }
            }
        }
        result
    }
}
