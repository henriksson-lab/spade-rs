// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

pub struct CoverageComparator<'a> {
    graph: &'a PositionGraph,
}

impl<'a> CoverageComparator<'a> {
    pub fn new(graph: &'a PositionGraph) -> Self {
        Self { graph }
    }

    pub fn value(&self, edge: EdgeId) -> f64 {
        CoverageIndex.coverage(self.graph, edge)
    }

    /// Ordered key for the queue's nonnegative coverage and edge-ID ranking.
    pub fn priority(graph: &PositionGraph, edge: EdgeId) -> u64 {
        CoverageIndex.coverage(graph, edge).to_bits()
    }

    pub fn compare(&self, first: EdgeId, second: EdgeId) -> Ordering {
        let lhs = u64::from(CoverageIndex.raw_coverage(self.graph, first))
            .wrapping_mul(self.graph.edge_length(second) as u64);
        let rhs = u64::from(CoverageIndex.raw_coverage(self.graph, second))
            .wrapping_mul(self.graph.edge_length(first) as u64);
        lhs.cmp(&rhs).then_with(|| first.cmp(&second))
    }

    pub fn less(&self, first: EdgeId, second: EdgeId) -> bool {
        self.compare(first, second).is_lt()
    }
}

pub struct LengthComparator<'a> {
    graph: &'a PositionGraph,
}

impl<'a> LengthComparator<'a> {
    pub fn new(graph: &'a PositionGraph) -> Self {
        Self { graph }
    }

    pub fn value(&self, edge: EdgeId) -> usize {
        self.graph.edge_length(edge)
    }

    pub fn compare(&self, first: EdgeId, second: EdgeId) -> Ordering {
        self.value(first)
            .cmp(&self.value(second))
            .then_with(|| first.cmp(&second))
    }

    pub fn less(&self, first: EdgeId, second: EdgeId) -> bool {
        self.compare(first, second).is_lt()
    }
}
