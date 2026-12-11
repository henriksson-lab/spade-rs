// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeSet, HashSet};

use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::math::xmath;

pub trait PutChecker<G> {
    fn check(&self, graph: &G, vertex: VertexId, edge: EdgeId, distance: usize) -> bool;
}

pub struct VertexPutChecker;

impl<G> PutChecker<G> for VertexPutChecker {
    fn check(&self, _graph: &G, _vertex: VertexId, _edge: EdgeId, _distance: usize) -> bool {
        true
    }
}

pub struct EdgeComponentPutChecker<'a> {
    edges: &'a BTreeSet<EdgeId>,
}

impl<'a> EdgeComponentPutChecker<'a> {
    pub fn new(edges: &'a BTreeSet<EdgeId>) -> Self {
        Self { edges }
    }
}

impl<G> PutChecker<G> for EdgeComponentPutChecker<'_> {
    fn check(&self, _graph: &G, _vertex: VertexId, edge: EdgeId, _distance: usize) -> bool {
        self.edges.contains(&edge)
    }
}

pub struct SubgraphPutChecker<'a> {
    subgraph: &'a BTreeSet<VertexId>,
}

impl<'a> SubgraphPutChecker<'a> {
    pub fn new(subgraph: &'a BTreeSet<VertexId>) -> Self {
        Self { subgraph }
    }
}

impl<G> PutChecker<G> for SubgraphPutChecker<'_> {
    fn check(&self, _graph: &G, vertex: VertexId, _edge: EdgeId, _distance: usize) -> bool {
        self.subgraph.contains(&vertex)
    }
}

pub struct BoundPutChecker {
    bound: usize,
}

impl BoundPutChecker {
    pub fn new(bound: usize) -> Self {
        Self { bound }
    }
}

impl<G> PutChecker<G> for BoundPutChecker {
    fn check(&self, _graph: &G, _vertex: VertexId, _edge: EdgeId, distance: usize) -> bool {
        distance <= self.bound
    }
}

pub struct LengthPutChecker {
    length_threshold: usize,
}

impl LengthPutChecker {
    pub fn new(length_threshold: usize) -> Self {
        Self { length_threshold }
    }
}

impl<G: GraphStatistics<EdgeId = EdgeId>> PutChecker<G> for LengthPutChecker {
    fn check(&self, graph: &G, _vertex: VertexId, edge: EdgeId, _distance: usize) -> bool {
        graph.length(edge) <= self.length_threshold
    }
}

pub struct ForbiddenEdgesPutChecker {
    edges: HashSet<EdgeId>,
}

impl ForbiddenEdgesPutChecker {
    pub fn new(edges: &HashSet<EdgeId>) -> Self {
        Self {
            edges: edges.clone(),
        }
    }
}

impl<G> PutChecker<G> for ForbiddenEdgesPutChecker {
    fn check(&self, _graph: &G, _vertex: VertexId, edge: EdgeId, _distance: usize) -> bool {
        !self.edges.contains(&edge)
    }
}

pub struct CoveragePutChecker {
    coverage_low_bound: f64,
    bound: usize,
}

impl CoveragePutChecker {
    pub fn new(coverage_low_bound: f64, bound: usize) -> Self {
        Self {
            coverage_low_bound,
            bound,
        }
    }
}

impl<G: GraphStatistics<EdgeId = EdgeId>> PutChecker<G> for CoveragePutChecker {
    fn check(&self, graph: &G, _vertex: VertexId, edge: EdgeId, distance: usize) -> bool {
        xmath::gr(graph.coverage(edge), self.coverage_low_bound) && distance <= self.bound
    }
}

pub struct AndPutChecker<T> {
    put_checkers: T,
}

impl<T> AndPutChecker<T> {
    pub fn new(put_checkers: T) -> Self {
        Self { put_checkers }
    }
}

impl<G, T: PutChecker<G>> PutChecker<G> for AndPutChecker<T> {
    fn check(&self, graph: &G, vertex: VertexId, edge: EdgeId, distance: usize) -> bool {
        self.put_checkers.check(graph, vertex, edge, distance)
    }
}

impl<G> PutChecker<G> for () {
    fn check(&self, _graph: &G, _vertex: VertexId, _edge: EdgeId, _distance: usize) -> bool {
        true
    }
}

impl<G, A: PutChecker<G>, B: PutChecker<G>> PutChecker<G> for (A, B) {
    fn check(&self, graph: &G, vertex: VertexId, edge: EdgeId, distance: usize) -> bool {
        self.0.check(graph, vertex, edge, distance) && self.1.check(graph, vertex, edge, distance)
    }
}

impl<G, A: PutChecker<G>, B: PutChecker<G>, C: PutChecker<G>> PutChecker<G> for (A, B, C) {
    fn check(&self, graph: &G, vertex: VertexId, edge: EdgeId, distance: usize) -> bool {
        self.0.check(graph, vertex, edge, distance)
            && self.1.check(graph, vertex, edge, distance)
            && self.2.check(graph, vertex, edge, distance)
    }
}
