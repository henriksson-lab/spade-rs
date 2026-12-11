// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

use crate::common::assembly_graph::core::graph::Graph;

use super::scaffold_vertex::ScaffoldVertex;

pub type ScaffoldGraphVertex = ScaffoldVertex;
pub type ScaffoldEdgeId = usize;
pub type VertexStorage = BTreeSet<ScaffoldVertex>;
pub type EdgeStorage = BTreeMap<ScaffoldEdgeId, ScaffoldEdge>;
pub type AdjacencyStorage = BTreeMap<ScaffoldVertex, Vec<ScaffoldEdgeId>>;

static NEXT_SCAFFOLD_EDGE_ID: AtomicUsize = AtomicUsize::new(0);

#[derive(Clone, Debug)]
pub struct ScaffoldEdge {
    id: ScaffoldEdgeId,
    start: ScaffoldVertex,
    end: ScaffoldVertex,
    color: usize,
    weight: f64,
    length: usize,
}

impl ScaffoldEdge {
    pub fn new(
        start: ScaffoldVertex,
        end: ScaffoldVertex,
        color: usize,
        weight: f64,
        length: usize,
    ) -> Self {
        Self {
            id: NEXT_SCAFFOLD_EDGE_ID.fetch_add(1, AtomicOrdering::Relaxed),
            start,
            end,
            color,
            weight,
            length,
        }
    }

    pub fn get_id(&self) -> ScaffoldEdgeId {
        self.id
    }

    pub fn get_color(&self) -> usize {
        self.color
    }

    pub fn get_weight(&self) -> f64 {
        self.weight
    }

    pub fn get_length(&self) -> usize {
        self.length
    }

    pub fn get_start(&self) -> &ScaffoldVertex {
        &self.start
    }

    pub fn get_end(&self) -> &ScaffoldVertex {
        &self.end
    }

    pub fn compare_by_id(&self, other: &Self) -> Ordering {
        self.id.cmp(&other.id)
    }
}

impl Default for ScaffoldEdge {
    fn default() -> Self {
        Self::new(
            ScaffoldVertex::default(),
            ScaffoldVertex::default(),
            usize::MAX,
            0.0,
            0,
        )
    }
}

impl PartialEq for ScaffoldEdge {
    fn eq(&self, other: &Self) -> bool {
        self.color == other.color
            && self.weight == other.weight
            && self.start == other.start
            && self.end == other.end
    }
}

#[derive(Clone)]
pub struct ScaffoldGraph<'g> {
    assembly_graph: &'g Graph,
    vertices: VertexStorage,
    edges: EdgeStorage,
    outgoing_edges: AdjacencyStorage,
    incoming_edges: AdjacencyStorage,
}

impl<'g> ScaffoldGraph<'g> {
    pub fn new(assembly_graph: &'g Graph) -> Self {
        Self {
            assembly_graph,
            vertices: BTreeSet::new(),
            edges: BTreeMap::new(),
            outgoing_edges: BTreeMap::new(),
            incoming_edges: BTreeMap::new(),
        }
    }

    pub fn exists_vertex(&self, vertex: &ScaffoldVertex) -> bool {
        self.vertices.contains(vertex)
    }

    pub fn exists_edge(&self, edge: &ScaffoldEdge) -> bool {
        self.outgoing_edges(&edge.start)
            .any(|stored| stored == edge)
    }

    pub fn conjugate_vertex(&self, vertex: &ScaffoldVertex) -> ScaffoldVertex {
        vertex.get_conjugate_from_graph(self.assembly_graph)
    }

    pub fn conjugate_edge(&self, edge: &ScaffoldEdge) -> ScaffoldEdge {
        ScaffoldEdge::new(
            self.conjugate_vertex(&edge.end),
            self.conjugate_vertex(&edge.start),
            edge.color,
            edge.weight,
            0,
        )
    }

    pub fn add_vertex(&mut self, vertex: ScaffoldVertex) -> bool {
        if self.exists_vertex(&vertex) {
            return false;
        }
        let conjugate = self.conjugate_vertex(&vertex);
        assert!(!self.exists_vertex(&conjugate));
        self.vertices.insert(vertex);
        self.vertices.insert(conjugate);
        true
    }

    pub fn add_vertices(&mut self, vertices: impl IntoIterator<Item = ScaffoldVertex>) {
        for vertex in vertices {
            self.add_vertex(vertex);
        }
    }

    /// Inserts one oriented scaffold connection. Its endpoints must already exist.
    pub fn add_edge(
        &mut self,
        start: ScaffoldVertex,
        end: ScaffoldVertex,
        color: usize,
        weight: f64,
        length: usize,
    ) -> bool {
        let edge = ScaffoldEdge::new(start, end, color, weight, length);
        if self.exists_edge(&edge) {
            return false;
        }
        self.add_edge_simple(edge);
        true
    }

    pub fn add_edge_from(&mut self, edge: &ScaffoldEdge) -> bool {
        self.add_edge(
            edge.start.clone(),
            edge.end.clone(),
            edge.color,
            edge.weight,
            edge.length,
        )
    }

    pub fn add_edge_simple(&mut self, edge: ScaffoldEdge) {
        assert!(self.exists_vertex(&edge.start) && self.exists_vertex(&edge.end));
        assert!(
            !self.edges.contains_key(&edge.id),
            "duplicate scaffold edge ID"
        );
        self.outgoing_edges
            .entry(edge.start.clone())
            .or_default()
            .push(edge.id);
        self.incoming_edges
            .entry(edge.end.clone())
            .or_default()
            .push(edge.id);
        self.edges.insert(edge.id, edge);
    }

    fn remove_adjacency(
        adjacency: &mut AdjacencyStorage,
        vertex: &ScaffoldVertex,
        id: ScaffoldEdgeId,
    ) {
        let edges = adjacency
            .get_mut(vertex)
            .expect("scaffold edge has no adjacency row");
        edges.retain(|&other| other != id);
        if edges.is_empty() {
            adjacency.remove(vertex);
        }
    }

    pub fn remove_edge_by_id(&mut self, id: ScaffoldEdgeId) -> Option<ScaffoldEdge> {
        let edge = self.edges.remove(&id)?;
        Self::remove_adjacency(&mut self.outgoing_edges, &edge.start, id);
        Self::remove_adjacency(&mut self.incoming_edges, &edge.end, id);
        Some(edge)
    }

    pub fn remove_edge(&mut self, edge: &ScaffoldEdge) -> bool {
        let matching: Vec<_> = self
            .outgoing_edges(&edge.start)
            .filter(|&stored| stored == edge)
            .map(ScaffoldEdge::get_id)
            .collect();
        for &id in &matching {
            self.remove_edge_by_id(id);
        }
        !matching.is_empty()
    }

    pub fn remove_vertex(&mut self, vertex: &ScaffoldVertex) -> bool {
        if !self.exists_vertex(vertex) {
            return false;
        }
        let conjugate = self.conjugate_vertex(vertex);
        assert!(self.exists_vertex(&conjugate));
        let incident: BTreeSet<_> = [vertex, &conjugate]
            .into_iter()
            .flat_map(|vertex| {
                self.incoming_edges(vertex)
                    .chain(self.outgoing_edges(vertex))
            })
            .map(ScaffoldEdge::get_id)
            .collect();
        for id in incident {
            self.remove_edge_by_id(id);
        }
        self.vertices.remove(vertex);
        self.vertices.remove(&conjugate);
        true
    }

    pub fn is_vertex_isolated(&self, vertex: &ScaffoldVertex) -> bool {
        self.incoming_edge_count(vertex) == 0 && self.outgoing_edge_count(vertex) == 0
    }

    pub fn vertices(&self) -> impl ExactSizeIterator<Item = &ScaffoldVertex> + DoubleEndedIterator {
        self.vertices.iter()
    }

    pub fn edges(&self) -> impl ExactSizeIterator<Item = &ScaffoldEdge> + DoubleEndedIterator {
        self.edges.values()
    }

    pub fn int_vertex_id(&self, vertex: &ScaffoldVertex) -> u64 {
        vertex.int_id()
    }

    pub fn int_edge_id(&self, edge: &ScaffoldEdge) -> ScaffoldEdgeId {
        edge.get_id()
    }

    pub fn edge_start<'e>(&self, edge: &'e ScaffoldEdge) -> &'e ScaffoldVertex {
        edge.get_start()
    }

    pub fn edge_end<'e>(&self, edge: &'e ScaffoldEdge) -> &'e ScaffoldVertex {
        edge.get_end()
    }

    pub fn vertex_count(&self) -> usize {
        self.vertices.len()
    }

    pub fn edge_count(&self) -> usize {
        self.edges.len()
    }

    pub fn assembly_graph(&self) -> &'g Graph {
        self.assembly_graph
    }

    pub(super) fn adjacent_edges<'a>(
        &'a self,
        vertex: &ScaffoldVertex,
        outgoing: bool,
    ) -> impl ExactSizeIterator<Item = &'a ScaffoldEdge> + DoubleEndedIterator + use<'a, 'g> {
        let adjacency = if outgoing {
            &self.outgoing_edges
        } else {
            &self.incoming_edges
        };
        adjacency
            .get(vertex)
            .map(Vec::as_slice)
            .unwrap_or_default()
            .iter()
            .map(|id| &self.edges[id])
    }

    pub fn outgoing_edges<'a>(
        &'a self,
        vertex: &ScaffoldVertex,
    ) -> impl ExactSizeIterator<Item = &'a ScaffoldEdge> + DoubleEndedIterator + use<'a, 'g> {
        self.adjacent_edges(vertex, true)
    }

    pub fn incoming_edges<'a>(
        &'a self,
        vertex: &ScaffoldVertex,
    ) -> impl ExactSizeIterator<Item = &'a ScaffoldEdge> + DoubleEndedIterator + use<'a, 'g> {
        self.adjacent_edges(vertex, false)
    }

    pub fn outgoing_edge_count(&self, vertex: &ScaffoldVertex) -> usize {
        self.outgoing_edges.get(vertex).map_or(0, Vec::len)
    }

    pub fn incoming_edge_count(&self, vertex: &ScaffoldVertex) -> usize {
        self.incoming_edges.get(vertex).map_or(0, Vec::len)
    }

    pub fn has_unique_outgoing(&self, vertex: &ScaffoldVertex) -> bool {
        self.outgoing_edge_count(vertex) == 1
    }

    pub fn has_unique_incoming(&self, vertex: &ScaffoldVertex) -> bool {
        self.incoming_edge_count(vertex) == 1
    }

    pub fn unique_outgoing(&self, vertex: &ScaffoldVertex) -> Option<&ScaffoldEdge> {
        self.has_unique_outgoing(vertex)
            .then(|| self.outgoing_edges(vertex).next())
            .flatten()
    }

    pub fn unique_incoming(&self, vertex: &ScaffoldVertex) -> Option<&ScaffoldEdge> {
        self.has_unique_incoming(vertex)
            .then(|| self.incoming_edges(vertex).next())
            .flatten()
    }

    pub fn print(&self, output: &mut (impl Write + ?Sized)) -> io::Result<()> {
        for vertex in self.vertices() {
            writeln!(
                output,
                "Vertex {} ~ {}: len = {}, cov = {}",
                self.int_vertex_id(vertex),
                self.int_vertex_id(&self.conjugate_vertex(vertex)),
                self.vertex_length(vertex),
                self.coverage(vertex),
            )?;
        }
        for edge in self.edges() {
            writeln!(
                output,
                "Edge {}: {} -> {}, lib index = {}, weight {}, length = {}",
                edge.get_id(),
                self.int_vertex_id(&edge.start),
                self.int_vertex_id(&edge.end),
                edge.color,
                edge.weight,
                edge.length,
            )?;
        }
        Ok(())
    }

    pub fn vertex_str(&self, vertex: &ScaffoldVertex) -> String {
        vertex.str(self.assembly_graph)
    }

    pub fn edge_str(&self, edge: &ScaffoldEdge) -> String {
        format!(
            "({}, {})",
            self.int_vertex_id(&edge.start),
            self.int_vertex_id(&edge.end)
        )
    }

    pub fn vertex_length(&self, vertex: &ScaffoldVertex) -> usize {
        vertex.get_length_from_graph(self.assembly_graph)
    }

    pub fn edge_length(&self, edge: &ScaffoldEdge) -> usize {
        edge.get_length()
    }

    pub fn coverage(&self, vertex: &ScaffoldVertex) -> f64 {
        vertex.get_coverage_from_graph(self.assembly_graph)
    }

    pub fn swap(&mut self, other: &mut Self) {
        assert!(std::ptr::eq(self.assembly_graph, other.assembly_graph));
        std::mem::swap(self, other);
    }
}
