// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::marker::PhantomData;

use super::length_calculator::EdgeLength;
use super::neighbours_iterator::{NeighbourIteratorFactory, VertexNeighbour};
use super::vertex_process_checker::ProcessChecker;
use super::vertex_put_checker::PutChecker;
use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};

pub trait DijkstraSettings<G> {
    type NeighbourFactory: NeighbourIteratorFactory<G>;

    fn init(&mut self, vertex: VertexId);
    fn get_length(&self, graph: &G, edge: EdgeId) -> usize;
    fn check_process_vertex(&mut self, vertex: VertexId, distance: usize) -> bool;
    fn check_put_vertex(
        &mut self,
        graph: &G,
        vertex: VertexId,
        edge: EdgeId,
        length: usize,
    ) -> bool;

    fn get_iterator(graph: &G, vertex: VertexId) -> impl Iterator<Item = VertexNeighbour> + '_ {
        Self::NeighbourFactory::create_iterator(graph, vertex)
    }
}

pub struct ComposedDijkstraSettings<L, P, F, N> {
    len_calc: L,
    vert_proc_checker: P,
    vert_put_checker: F,
    neigh_iter_factory: PhantomData<N>,
}

impl<L, P, F, N> ComposedDijkstraSettings<L, P, F, N> {
    pub fn new(len_calc: L, vert_proc_checker: P, vert_put_checker: F, _factory: N) -> Self {
        Self {
            len_calc,
            vert_proc_checker,
            vert_put_checker,
            neigh_iter_factory: PhantomData,
        }
    }
}

impl<G, L, P, F, N> DijkstraSettings<G> for ComposedDijkstraSettings<L, P, F, N>
where
    L: EdgeLength<G>,
    P: ProcessChecker,
    F: PutChecker<G>,
    N: NeighbourIteratorFactory<G>,
{
    type NeighbourFactory = N;

    fn init(&mut self, _vertex: VertexId) {}

    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        self.len_calc.get_length(graph, edge)
    }

    fn check_process_vertex(&mut self, vertex: VertexId, distance: usize) -> bool {
        self.vert_proc_checker.check(vertex, distance)
    }

    fn check_put_vertex(
        &mut self,
        graph: &G,
        vertex: VertexId,
        edge: EdgeId,
        length: usize,
    ) -> bool {
        self.vert_put_checker.check(graph, vertex, edge, length)
    }
}

pub struct CountingDijkstraSettings<N> {
    neigh_iter_factory: PhantomData<N>,
    max_size: usize,
    edge_length_bound: usize,
    current: usize,
}

impl<N> CountingDijkstraSettings<N> {
    pub fn new(_factory: N, max_size: usize, edge_length_bound: usize) -> Self {
        Self {
            neigh_iter_factory: PhantomData,
            max_size,
            edge_length_bound,
            current: 0,
        }
    }
}

impl<G, N> DijkstraSettings<G> for CountingDijkstraSettings<N>
where
    G: GraphStatistics<EdgeId = EdgeId>,
    N: NeighbourIteratorFactory<G>,
{
    type NeighbourFactory = N;

    fn init(&mut self, _vertex: VertexId) {
        self.current = 0;
    }

    fn get_length(&self, graph: &G, edge: EdgeId) -> usize {
        let length = graph.length(edge);
        if length <= self.edge_length_bound {
            length
        } else {
            usize::MAX
        }
    }

    fn check_process_vertex(&mut self, _vertex: VertexId, _distance: usize) -> bool {
        self.current < self.max_size
    }

    fn check_put_vertex(
        &mut self,
        graph: &G,
        _vertex: VertexId,
        edge: EdgeId,
        _length: usize,
    ) -> bool {
        if self.current < self.max_size {
            self.current += 1;
        }
        self.current < self.max_size && self.get_length(graph, edge) < usize::MAX
    }
}
