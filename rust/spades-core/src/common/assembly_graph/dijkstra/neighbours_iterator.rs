// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::directions::DirectedGraph;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct VertexNeighbour {
    pub vertex: VertexId,
    pub edge: EdgeId,
}

impl VertexNeighbour {
    pub fn new(vertex: VertexId, edge: EdgeId) -> Self {
        Self { vertex, edge }
    }
}

pub fn forward_neighbour_iterator<G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    vertex: VertexId,
) -> impl Iterator<Item = VertexNeighbour> + '_ {
    graph
        .out_edges(vertex)
        .map(|edge| VertexNeighbour::new(graph.edge_end(edge), edge))
}

pub fn backward_neighbour_iterator<G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    vertex: VertexId,
) -> impl Iterator<Item = VertexNeighbour> + '_ {
    graph
        .in_edges(vertex)
        .map(|edge| VertexNeighbour::new(graph.edge_start(edge), edge))
}

pub fn unoriented_neighbour_iterator<G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    vertex: VertexId,
) -> impl Iterator<Item = VertexNeighbour> + '_ {
    forward_neighbour_iterator(graph, vertex).chain(backward_neighbour_iterator(graph, vertex))
}

pub trait NeighbourIteratorFactory<G> {
    fn create_iterator(graph: &G, vertex: VertexId) -> impl Iterator<Item = VertexNeighbour> + '_;
}

pub struct ForwardNeighbourIteratorFactory;

impl<G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>> NeighbourIteratorFactory<G>
    for ForwardNeighbourIteratorFactory
{
    fn create_iterator(graph: &G, vertex: VertexId) -> impl Iterator<Item = VertexNeighbour> + '_ {
        forward_neighbour_iterator(graph, vertex)
    }
}

pub struct BackwardNeighbourIteratorFactory;

impl<G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>> NeighbourIteratorFactory<G>
    for BackwardNeighbourIteratorFactory
{
    fn create_iterator(graph: &G, vertex: VertexId) -> impl Iterator<Item = VertexNeighbour> + '_ {
        backward_neighbour_iterator(graph, vertex)
    }
}

pub struct UnorientedNeighbourIteratorFactory;

impl<G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>> NeighbourIteratorFactory<G>
    for UnorientedNeighbourIteratorFactory
{
    fn create_iterator(graph: &G, vertex: VertexId) -> impl Iterator<Item = VertexNeighbour> + '_ {
        unoriented_neighbour_iterator(graph, vertex)
    }
}
