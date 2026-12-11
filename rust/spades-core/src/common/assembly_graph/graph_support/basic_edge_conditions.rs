// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::basic_vertex_conditions::{TerminalVertexCondition, VertexCondition};
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::math::xmath;

pub type EdgePredicate<'a> = dyn Fn(&PositionGraph, EdgeId) -> bool + 'a;

pub trait EdgeCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool;
}

impl<F: Fn(&PositionGraph, EdgeId) -> bool> EdgeCondition for F {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self(graph, edge)
    }
}

pub struct IsolatedEdgeCondition;

impl EdgeCondition for IsolatedEdgeCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        TerminalVertexCondition.check(graph, graph.edge_start(edge))
            && TerminalVertexCondition.check(graph, graph.edge_end(edge))
    }
}

pub fn has_alternatives(graph: &PositionGraph, edge: EdgeId) -> bool {
    graph.outgoing_edge_count(graph.edge_start(edge)) > 1
        && graph.incoming_edge_count(graph.edge_end(edge)) > 1
}

pub struct AlternativesPresenceCondition;

impl EdgeCondition for AlternativesPresenceCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        has_alternatives(graph, edge)
    }
}

pub fn add_alternatives_presence_condition(
    condition: impl EdgeCondition,
) -> impl Fn(&PositionGraph, EdgeId) -> bool {
    move |graph, edge| {
        AlternativesPresenceCondition.check(graph, edge) && condition.check(graph, edge)
    }
}

pub struct CoverageUpperBound {
    max_coverage: f64,
}

impl CoverageUpperBound {
    pub fn new(max_coverage: f64) -> Self {
        Self { max_coverage }
    }
}

impl EdgeCondition for CoverageUpperBound {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        xmath::le(CoverageIndex.coverage(graph, edge), self.max_coverage)
    }
}

pub struct LengthUpperBound {
    max_length: usize,
}

impl LengthUpperBound {
    pub fn new(max_length: usize) -> Self {
        Self { max_length }
    }
}

impl EdgeCondition for LengthUpperBound {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_length(edge) <= self.max_length
    }
}

pub struct SelfConjugateCondition;

impl EdgeCondition for SelfConjugateCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        edge == graph.conjugate_edge(edge)
    }
}
