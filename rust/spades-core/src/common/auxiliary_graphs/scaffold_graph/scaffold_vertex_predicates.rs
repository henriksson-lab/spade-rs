// Copyright (c) 2019 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::Arc;

use crate::common::assembly_graph::core::graph::Graph;

use super::scaffold_vertex::ScaffoldVertex;

pub trait ScaffoldVertexPredicate {
    fn check(&self, vertex: &ScaffoldVertex) -> bool;
}

impl<F: Fn(&ScaffoldVertex) -> bool> ScaffoldVertexPredicate for F {
    fn check(&self, vertex: &ScaffoldVertex) -> bool {
        self(vertex)
    }
}

pub struct LengthChecker<'g> {
    length_threshold: usize,
    graph: &'g Graph,
}

impl<'g> LengthChecker<'g> {
    pub fn new(length_threshold: usize, graph: &'g Graph) -> Self {
        Self {
            length_threshold,
            graph,
        }
    }
}

impl ScaffoldVertexPredicate for LengthChecker<'_> {
    fn check(&self, vertex: &ScaffoldVertex) -> bool {
        vertex.get_length_from_graph(self.graph) < self.length_threshold
    }
}

pub struct AndPredicate<'a> {
    first: Arc<dyn ScaffoldVertexPredicate + 'a>,
    second: Arc<dyn ScaffoldVertexPredicate + 'a>,
}

impl<'a> AndPredicate<'a> {
    pub fn new(
        first: Arc<dyn ScaffoldVertexPredicate + 'a>,
        second: Arc<dyn ScaffoldVertexPredicate + 'a>,
    ) -> Self {
        Self { first, second }
    }
}

impl ScaffoldVertexPredicate for AndPredicate<'_> {
    fn check(&self, vertex: &ScaffoldVertex) -> bool {
        self.first.check(vertex) && self.second.check(vertex)
    }
}
