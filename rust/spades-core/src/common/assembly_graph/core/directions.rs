// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

/// Graph access required by the forward and backward views.
pub trait DirectedGraph {
    type EdgeId: Copy;
    type VertexId: Copy;

    fn out_edges(&self, vertex: Self::VertexId) -> impl Iterator<Item = Self::EdgeId> + '_;
    fn in_edges(&self, vertex: Self::VertexId) -> impl Iterator<Item = Self::EdgeId> + '_;
    fn outgoing_edge_count(&self, vertex: Self::VertexId) -> usize;
    fn incoming_edge_count(&self, vertex: Self::VertexId) -> usize;
    fn edge_start(&self, edge: Self::EdgeId) -> Self::VertexId;
    fn edge_end(&self, edge: Self::EdgeId) -> Self::VertexId;
}

pub trait AbstractDirection<G: DirectedGraph> {
    fn graph(&self) -> &G;
    fn outgoing_edges(&self, vertex: G::VertexId) -> Vec<G::EdgeId>;
    fn incoming_edges(&self, vertex: G::VertexId) -> Vec<G::EdgeId>;
    fn outgoing_edge_count(&self, vertex: G::VertexId) -> usize;
    fn incoming_edge_count(&self, vertex: G::VertexId) -> usize;
    fn edge_start(&self, edge: G::EdgeId) -> G::VertexId;
    fn edge_end(&self, edge: G::EdgeId) -> G::VertexId;

    fn check_unique_outgoing_edge(&self, vertex: G::VertexId) -> bool {
        self.outgoing_edge_count(vertex) == 1
    }

    fn get_unique_outgoing_edge(&self, vertex: G::VertexId) -> G::EdgeId {
        self.outgoing_edges(vertex)[0]
    }

    fn check_unique_incoming_edge(&self, vertex: G::VertexId) -> bool {
        self.incoming_edge_count(vertex) == 1
    }

    fn get_unique_incoming_edge(&self, vertex: G::VertexId) -> G::EdgeId {
        self.incoming_edges(vertex)[0]
    }

    fn is_forward(&self) -> bool;
}

pub struct ForwardDirection<'a, G>(&'a G);

impl<'a, G: DirectedGraph> ForwardDirection<'a, G> {
    pub fn new(graph: &'a G) -> Self {
        Self(graph)
    }
}

impl<G: DirectedGraph> AbstractDirection<G> for ForwardDirection<'_, G> {
    fn graph(&self) -> &G {
        self.0
    }

    fn outgoing_edges(&self, vertex: G::VertexId) -> Vec<G::EdgeId> {
        self.graph().out_edges(vertex).collect()
    }

    fn incoming_edges(&self, vertex: G::VertexId) -> Vec<G::EdgeId> {
        self.graph().in_edges(vertex).collect()
    }

    fn outgoing_edge_count(&self, vertex: G::VertexId) -> usize {
        self.graph().outgoing_edge_count(vertex)
    }

    fn incoming_edge_count(&self, vertex: G::VertexId) -> usize {
        self.graph().incoming_edge_count(vertex)
    }

    fn edge_start(&self, edge: G::EdgeId) -> G::VertexId {
        self.graph().edge_start(edge)
    }

    fn edge_end(&self, edge: G::EdgeId) -> G::VertexId {
        self.graph().edge_end(edge)
    }

    fn is_forward(&self) -> bool {
        true
    }
}

pub struct BackwardDirection<'a, G>(&'a G);

impl<'a, G: DirectedGraph> BackwardDirection<'a, G> {
    pub fn new(graph: &'a G) -> Self {
        Self(graph)
    }
}

impl<G: DirectedGraph> AbstractDirection<G> for BackwardDirection<'_, G> {
    fn graph(&self) -> &G {
        self.0
    }

    fn outgoing_edges(&self, vertex: G::VertexId) -> Vec<G::EdgeId> {
        self.graph().in_edges(vertex).collect()
    }

    fn incoming_edges(&self, vertex: G::VertexId) -> Vec<G::EdgeId> {
        self.graph().out_edges(vertex).collect()
    }

    fn outgoing_edge_count(&self, vertex: G::VertexId) -> usize {
        self.graph().incoming_edge_count(vertex)
    }

    fn incoming_edge_count(&self, vertex: G::VertexId) -> usize {
        self.graph().outgoing_edge_count(vertex)
    }

    fn edge_start(&self, edge: G::EdgeId) -> G::VertexId {
        self.graph().edge_end(edge)
    }

    fn edge_end(&self, edge: G::EdgeId) -> G::VertexId {
        self.graph().edge_start(edge)
    }

    fn is_forward(&self) -> bool {
        false
    }
}
