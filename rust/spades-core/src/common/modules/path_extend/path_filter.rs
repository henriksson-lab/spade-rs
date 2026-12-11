// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::{
    core::coverage::CoverageIndex,
    paths::bidirectional_path::{BidirectionalPath, PathGraph},
};
use crate::common::math::xmath;

pub trait AbstractPathCondition {
    fn check(&self, path: &BidirectionalPath) -> bool;
}

#[derive(Default)]
pub struct EmptyPathCondition;

impl AbstractPathCondition for EmptyPathCondition {
    fn check(&self, path: &BidirectionalPath) -> bool {
        path.is_empty()
    }
}

pub struct LengthPathCondition {
    min_length: usize,
}

impl LengthPathCondition {
    pub fn new(min_length: usize) -> Self {
        Self { min_length }
    }
}

impl AbstractPathCondition for LengthPathCondition {
    fn check(&self, path: &BidirectionalPath) -> bool {
        path.length() <= self.min_length
    }
}

pub struct CoveragePathCondition<'g> {
    graph: &'g PathGraph,
    coverage: f64,
}

impl<'g> CoveragePathCondition<'g> {
    pub fn new(graph: &'g PathGraph, coverage: f64) -> Self {
        Self { graph, coverage }
    }
}

impl AbstractPathCondition for CoveragePathCondition<'_> {
    fn check(&self, path: &BidirectionalPath) -> bool {
        path.iter()
            .all(|edge| !xmath::gr(CoverageIndex.coverage(self.graph, edge), self.coverage))
    }
}

pub struct IsolatedPathCondition<'g> {
    graph: &'g PathGraph,
}

impl<'g> IsolatedPathCondition<'g> {
    pub fn new(graph: &'g PathGraph) -> Self {
        Self { graph }
    }
}

impl AbstractPathCondition for IsolatedPathCondition<'_> {
    fn check(&self, path: &BidirectionalPath) -> bool {
        if path.is_empty() {
            return true;
        }
        if path.size() <= 2 {
            let start = self.graph.edge_start(path.front());
            let end = self.graph.edge_end(path.back());
            return self.graph.incoming_edge_count(start) == 0
                && self.graph.outgoing_edge_count(end) == 0;
        }
        false
    }
}
