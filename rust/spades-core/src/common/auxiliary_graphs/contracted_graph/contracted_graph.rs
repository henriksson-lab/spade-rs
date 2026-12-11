// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};

use crate::common::{
    assembly_graph::core::graph::{Graph, VertexId},
    sequence::sequence::Sequence,
};

use super::super::scaffold_graph::scaffold_vertex::{ScaffoldVertex, ScaffoldVertexT};

#[derive(Default)]
pub struct AdjacencyMap {
    data: BTreeMap<VertexId, BTreeSet<ScaffoldVertex>>,
}

impl AdjacencyMap {
    pub fn new(vertex: VertexId, edge: ScaffoldVertex) -> Self {
        Self {
            data: BTreeMap::from([(vertex, BTreeSet::from([edge]))]),
        }
    }

    pub fn insert_pair(&mut self, vertex: VertexId, edge: ScaffoldVertex) {
        self.data.entry(vertex).or_default().insert(edge);
    }

    pub fn remove_pair(&mut self, vertex: VertexId, edge: &ScaffoldVertex) {
        let edges = self.data.get_mut(&vertex).expect("adjacent vertex");
        edges.remove(edge);
        if edges.is_empty() {
            self.data.remove(&vertex);
        }
    }

    pub fn contains(&self, vertex: VertexId, edge: &ScaffoldVertex) -> bool {
        self.data
            .get(&vertex)
            .is_some_and(|edges| edges.contains(edge))
    }

    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    pub fn len(&self) -> usize {
        self.data.len()
    }

    pub fn iter(&self) -> impl Iterator<Item = (VertexId, &BTreeSet<ScaffoldVertex>)> {
        self.data.iter().map(|(&vertex, edges)| (vertex, edges))
    }

    fn edges(&self) -> impl Iterator<Item = &ScaffoldVertex> {
        self.data.values().flat_map(BTreeSet::iter)
    }

    fn degree(&self) -> usize {
        self.data.values().map(BTreeSet::len).sum()
    }
}

pub struct ContractedGraph<'g> {
    outgoing: BTreeMap<VertexId, AdjacencyMap>,
    incoming: BTreeMap<VertexId, AdjacencyMap>,
    vertices: BTreeSet<VertexId>,
    capacity: BTreeMap<VertexId, usize>,
    assembly_graph: &'g Graph,
}

impl<'g> ContractedGraph<'g> {
    pub fn new(assembly_graph: &'g Graph) -> Self {
        Self {
            outgoing: BTreeMap::new(),
            incoming: BTreeMap::new(),
            vertices: BTreeSet::new(),
            capacity: BTreeMap::new(),
            assembly_graph,
        }
    }

    pub fn insert_vertex(&mut self, vertex: VertexId) {
        if self.vertices.insert(vertex) {
            self.incoming.insert(vertex, AdjacencyMap::default());
            self.outgoing.insert(vertex, AdjacencyMap::default());
        }
    }

    pub fn insert_edge(&mut self, start: VertexId, end: VertexId, edge: ScaffoldVertex) {
        self.outgoing
            .get_mut(&start)
            .expect("known start")
            .insert_pair(end, edge.clone());
        self.incoming
            .get_mut(&end)
            .expect("known end")
            .insert_pair(start, edge);
    }

    pub fn remove_edge(&mut self, start: VertexId, end: VertexId, edge: &ScaffoldVertex) {
        let outgoing = self.outgoing.get_mut(&start).expect("known start");
        if outgoing.contains(end, edge) {
            outgoing.remove_pair(end, edge);
            self.incoming
                .get_mut(&end)
                .expect("known end")
                .remove_pair(start, edge);
        }
    }

    pub fn get_out_degree(&self, vertex: VertexId) -> usize {
        self.outgoing[&vertex].degree()
    }

    pub fn get_in_degree(&self, vertex: VertexId) -> usize {
        self.incoming[&vertex].degree()
    }

    pub fn get_capacity(&self, vertex: VertexId) -> usize {
        self.capacity[&vertex]
    }

    pub fn insert_capacity(&mut self, vertex: VertexId, capacity: usize) {
        self.capacity.insert(vertex, capacity);
    }

    pub fn contains_vertex(&self, vertex: VertexId) -> bool {
        self.vertices.contains(&vertex)
    }

    pub fn incoming_entries(
        &self,
        vertex: VertexId,
    ) -> impl Iterator<Item = (VertexId, &BTreeSet<ScaffoldVertex>)> {
        self.incoming[&vertex].iter()
    }

    pub fn outgoing_entries(
        &self,
        vertex: VertexId,
    ) -> impl Iterator<Item = (VertexId, &BTreeSet<ScaffoldVertex>)> {
        self.outgoing[&vertex].iter()
    }

    pub fn incoming_edges(&self, vertex: VertexId) -> impl Iterator<Item = &ScaffoldVertex> {
        self.incoming[&vertex].edges()
    }

    pub fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.incoming[&vertex].len()
    }

    pub fn outgoing_edges(&self, vertex: VertexId) -> impl Iterator<Item = &ScaffoldVertex> {
        self.outgoing[&vertex].edges()
    }

    pub fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.outgoing[&vertex].len()
    }

    pub fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        self.vertices.iter().copied()
    }

    pub fn size(&self) -> usize {
        self.vertices.len()
    }

    pub fn count_edges(&self) -> usize {
        self.vertices()
            .map(|vertex| self.get_out_degree(vertex))
            .sum()
    }

    pub fn get_assembly_graph(&self) -> &'g Graph {
        self.assembly_graph
    }

    pub fn edge_nucls(&self, edge: &ScaffoldVertex) -> &Sequence {
        assert_eq!(edge.get_type(), ScaffoldVertexT::Edge);
        self.assembly_graph.edge_nucls(edge.get_first_edge())
    }

    pub fn coverage(&self, edge: &ScaffoldVertex) -> f64 {
        edge.get_coverage_from_graph(self.assembly_graph)
    }

    pub fn length(&self, edge: &ScaffoldVertex) -> usize {
        edge.get_length_from_graph(self.assembly_graph)
    }

    pub fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        self.assembly_graph.conjugate_vertex(vertex)
    }

    pub fn conjugate_edge(&self, edge: &ScaffoldVertex) -> ScaffoldVertex {
        edge.get_conjugate_from_graph(self.assembly_graph)
    }
}
