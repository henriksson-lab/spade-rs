// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::borrow::Borrow;
use std::collections::BTreeSet;
use std::{mem, ptr};

use crate::common::io::graph::gfa_writer::GfaComponent;

use super::super::core::directions::DirectedGraph;
use super::super::core::graph::Graph;
use super::super::core::graph_core::{DataMaster, EdgeId, GraphCore, VertexId};
use super::super::core::observable_graph::ObservableGraph;

pub trait ComponentGraph: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId> {
    fn vertices(&self) -> impl Iterator<Item = VertexId> + '_;
    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId;
    fn conjugate_edge(&self, edge: EdgeId) -> EdgeId;
}

impl<M: DataMaster> ComponentGraph for GraphCore<M> {
    fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        GraphCore::vertices(self)
    }

    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        GraphCore::conjugate_vertex(self, vertex)
    }

    fn conjugate_edge(&self, edge: EdgeId) -> EdgeId {
        GraphCore::conjugate_edge(self, edge)
    }
}

impl<M: DataMaster> ComponentGraph for ObservableGraph<M> {
    fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        GraphCore::vertices(self)
    }

    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        GraphCore::conjugate_vertex(self, vertex)
    }

    fn conjugate_edge(&self, edge: EdgeId) -> EdgeId {
        GraphCore::conjugate_edge(self, edge)
    }
}

impl ComponentGraph for Graph {
    fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        GraphCore::vertices(self)
    }

    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        GraphCore::conjugate_vertex(self, vertex)
    }

    fn conjugate_edge(&self, edge: EdgeId) -> EdgeId {
        GraphCore::conjugate_edge(self, edge)
    }
}

pub struct GraphComponent<'g, G: ComponentGraph = Graph> {
    graph: &'g G,
    vertices: BTreeSet<VertexId>,
    edges: BTreeSet<EdgeId>,
    exits: BTreeSet<VertexId>,
    entrances: BTreeSet<VertexId>,
    name: String,
}

impl<G: ComponentGraph> Clone for GraphComponent<'_, G> {
    fn clone(&self) -> Self {
        Self {
            graph: self.graph,
            vertices: self.vertices.clone(),
            edges: self.edges.clone(),
            exits: self.exits.clone(),
            entrances: self.entrances.clone(),
            name: self.name.clone(),
        }
    }
}

impl<'g, G: ComponentGraph> GraphComponent<'g, G> {
    pub fn new(graph: &'g G, name: impl Into<String>) -> Self {
        Self {
            graph,
            vertices: BTreeSet::new(),
            edges: BTreeSet::new(),
            exits: BTreeSet::new(),
            entrances: BTreeSet::new(),
            name: name.into(),
        }
    }

    fn fill_vertices<I>(&mut self, vertices: I, add_conjugate: bool)
    where
        I: IntoIterator,
        I::Item: Borrow<VertexId>,
    {
        for vertex in vertices {
            let vertex = *vertex.borrow();
            self.vertices.insert(vertex);
            if add_conjugate {
                self.vertices.insert(self.graph.conjugate_vertex(vertex));
            }
        }
    }

    fn fill_edges<I>(&mut self, edges: I, add_conjugate: bool)
    where
        I: IntoIterator,
        I::Item: Borrow<EdgeId>,
    {
        for edge in edges {
            let edge = *edge.borrow();
            self.edges.insert(edge);
            if add_conjugate {
                self.edges.insert(self.graph.conjugate_edge(edge));
            }
        }
    }

    fn fill_induced_edges(&mut self) {
        for &vertex in &self.vertices {
            for edge in self.graph.out_edges(vertex) {
                if self.vertices.contains(&self.graph.edge_end(edge)) {
                    self.edges.insert(edge);
                }
            }
        }
    }

    fn fill_relevant_vertices(&mut self) {
        for &edge in &self.edges {
            self.vertices.insert(self.graph.edge_start(edge));
            self.vertices.insert(self.graph.edge_end(edge));
        }
    }

    fn find_entrances_and_exits(&mut self) {
        for &vertex in &self.vertices {
            if self
                .graph
                .in_edges(vertex)
                .any(|edge| !self.contains_edge(edge))
            {
                self.entrances.insert(vertex);
            }
            if self
                .graph
                .out_edges(vertex)
                .any(|edge| !self.contains_edge(edge))
            {
                self.exits.insert(vertex);
            }
        }
    }

    pub fn swap(&mut self, other: &mut Self) {
        assert!(ptr::eq(self.graph, other.graph));
        mem::swap(&mut self.name, &mut other.name);
        mem::swap(&mut self.vertices, &mut other.vertices);
        mem::swap(&mut self.edges, &mut other.edges);
        mem::swap(&mut self.exits, &mut other.exits);
        mem::swap(&mut self.entrances, &mut other.entrances);
    }

    fn fill_from_edges<I>(&mut self, edges: I, add_conjugate: bool)
    where
        I: IntoIterator,
        I::Item: Borrow<EdgeId>,
    {
        self.fill_edges(edges, add_conjugate);
        self.fill_relevant_vertices();
        self.find_entrances_and_exits();
    }

    pub fn from_vertices<I>(
        graph: &'g G,
        vertices: I,
        add_conjugate: bool,
        name: impl Into<String>,
    ) -> Self
    where
        I: IntoIterator,
        I::Item: Borrow<VertexId>,
    {
        let mut component = Self::new(graph, name);
        component.fill_vertices(vertices, add_conjugate);
        component.fill_induced_edges();
        component.find_entrances_and_exits();
        component
    }

    pub fn from_edges<I>(
        graph: &'g G,
        edges: I,
        add_conjugate: bool,
        name: impl Into<String>,
    ) -> Self
    where
        I: IntoIterator,
        I::Item: Borrow<EdgeId>,
    {
        let mut component = Self::new(graph, name);
        component.fill_from_edges(edges, add_conjugate);
        component
    }

    pub fn whole_graph(graph: &'g G, name: impl Into<String>) -> Self {
        Self::from_vertices(graph, graph.vertices(), false, name)
    }

    pub fn empty(graph: &'g G, name: impl Into<String>) -> Self {
        Self::new(graph, name)
    }

    /// Rebuilds the component from its edges, optionally including conjugates.
    pub fn from_component(component: &Self, add_conjugate: bool, name: impl Into<String>) -> Self {
        Self::from_edges(component.graph, component.edges(), add_conjugate, name)
    }

    pub fn g(&self) -> &'g G {
        self.graph
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn v_size(&self) -> usize {
        self.vertices.len()
    }

    pub fn e_size(&self) -> usize {
        self.edges.len()
    }

    pub fn contains_edge(&self, edge: EdgeId) -> bool {
        self.edges.contains(&edge)
    }

    pub fn contains_vertex(&self, vertex: VertexId) -> bool {
        self.vertices.contains(&vertex)
    }

    pub fn edge_iter(&self) -> impl ExactSizeIterator<Item = EdgeId> + DoubleEndedIterator + '_ {
        self.edges.iter().copied()
    }

    pub fn edges(&self) -> &BTreeSet<EdgeId> {
        &self.edges
    }

    pub fn vertices(&self) -> &BTreeSet<VertexId> {
        &self.vertices
    }

    pub fn vertex_iter(
        &self,
    ) -> impl ExactSizeIterator<Item = VertexId> + DoubleEndedIterator + '_ {
        self.vertices.iter().copied()
    }

    pub fn exits(&self) -> &BTreeSet<VertexId> {
        &self.exits
    }

    pub fn entrances(&self) -> &BTreeSet<VertexId> {
        &self.entrances
    }

    pub fn is_border(&self, vertex: VertexId) -> bool {
        self.exits.contains(&vertex) || self.entrances.contains(&vertex)
    }

    pub fn is_empty(&self) -> bool {
        self.vertices.is_empty()
    }
}

impl<G: ComponentGraph> GfaComponent for GraphComponent<'_, G> {
    fn edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.edge_iter()
    }

    fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        self.vertex_iter()
    }

    fn contains(&self, edge: EdgeId) -> bool {
        self.contains_edge(edge)
    }
}
