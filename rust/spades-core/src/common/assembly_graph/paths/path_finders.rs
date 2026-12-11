// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::directions::{
    AbstractDirection, BackwardDirection, DirectedGraph, ForwardDirection,
};

pub trait PathFinder<G: DirectedGraph> {
    fn find(&self, edge: G::EdgeId, direction: &dyn AbstractDirection<G>) -> Vec<G::EdgeId>;
}

pub struct UniquePathFinder;

impl<G> PathFinder<G> for UniquePathFinder
where
    G: DirectedGraph,
    G::EdgeId: Ord,
{
    fn find(&self, edge: G::EdgeId, direction: &dyn AbstractDirection<G>) -> Vec<G::EdgeId> {
        let mut path = vec![edge];
        let mut current = edge;
        let mut visited = BTreeSet::new();
        while direction.check_unique_outgoing_edge(direction.edge_end(current)) {
            current = direction.get_unique_outgoing_edge(direction.edge_end(current));
            if !visited.insert(current) {
                break;
            }
            path.push(current);
        }
        path
    }
}

impl UniquePathFinder {
    pub fn unique_path_forward<G: DirectedGraph>(
        &self,
        graph: &G,
        edge: G::EdgeId,
    ) -> Vec<G::EdgeId>
    where
        G::EdgeId: Ord,
    {
        self.find(edge, &ForwardDirection::new(graph))
    }

    pub fn unique_path_backward<G: DirectedGraph>(
        &self,
        graph: &G,
        edge: G::EdgeId,
    ) -> Vec<G::EdgeId>
    where
        G::EdgeId: Ord,
    {
        let mut path = self.find(edge, &BackwardDirection::new(graph));
        path.reverse();
        path
    }
}

pub struct TrivialPathFinder;

impl<G: DirectedGraph> PathFinder<G> for TrivialPathFinder {
    fn find(&self, edge: G::EdgeId, _direction: &dyn AbstractDirection<G>) -> Vec<G::EdgeId> {
        vec![edge]
    }
}

pub struct PlausiblePathFinder {
    length_bound: usize,
}

impl PlausiblePathFinder {
    pub fn new(length_bound: usize) -> Self {
        Self { length_bound }
    }
}

impl<G> PathFinder<G> for PlausiblePathFinder
where
    G: GraphStatistics,
    G::EdgeId: PartialEq,
{
    fn find(&self, edge: G::EdgeId, direction: &dyn AbstractDirection<G>) -> Vec<G::EdgeId> {
        Dfs::new(direction, self.length_bound).find(edge)
    }
}

struct Dfs<'a, G: DirectedGraph> {
    direction: &'a dyn AbstractDirection<G>,
    length_bound: usize,
}

impl<'a, G> Dfs<'a, G>
where
    G: GraphStatistics,
    G::EdgeId: PartialEq,
{
    fn new(direction: &'a dyn AbstractDirection<G>, length_bound: usize) -> Self {
        Self {
            direction,
            length_bound,
        }
    }

    fn find_from(&self, edge: G::EdgeId, length: usize) -> (usize, G::EdgeId) {
        let length = length.wrapping_add(self.direction.graph().length(edge));
        let cross = self.direction.edge_end(edge);
        let mut result = (length, edge);
        if length < self.length_bound && self.direction.check_unique_incoming_edge(cross) {
            for next in self.direction.outgoing_edges(cross) {
                let candidate = self.find_from(next, length);
                if candidate.0 > result.0 {
                    result = candidate;
                }
            }
        }
        result
    }

    fn restore_answer(&self, start: G::EdgeId, mut end: G::EdgeId) -> Vec<G::EdgeId> {
        let mut result = Vec::new();
        while end != start {
            result.push(end);
            end = self
                .direction
                .get_unique_incoming_edge(self.direction.edge_start(end));
        }
        result.push(start);
        result.reverse();
        result
    }

    fn find(&self, edge: G::EdgeId) -> Vec<G::EdgeId> {
        self.restore_answer(edge, self.find_from(edge, 0).1)
    }
}
