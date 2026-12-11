// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashSet;

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::graph_support::basic_edge_conditions::EdgeCondition;
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    TerminalVertexCondition, VertexCondition,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::math::xmath;

pub struct RelativeCoverageTipCondition {
    max_relative_coverage: f64,
}

impl RelativeCoverageTipCondition {
    pub fn new(max_relative_coverage: f64) -> Self {
        Self {
            max_relative_coverage,
        }
    }

    fn max_competitor_coverage_in(
        graph: &PositionGraph,
        tip: EdgeId,
        edges: impl Iterator<Item = EdgeId>,
    ) -> f64 {
        edges
            .filter(|&edge| edge != tip && graph.edge_start(edge) != graph.edge_end(edge))
            .map(|edge| CoverageIndex.coverage(graph, edge))
            .fold(0.0, f64::max)
    }

    fn max_competitor_coverage(graph: &PositionGraph, tip: EdgeId) -> f64 {
        let start = graph.edge_start(tip);
        let end = graph.edge_end(tip);
        Self::max_competitor_coverage_in(graph, tip, graph.outgoing_edges(start)).max(
            Self::max_competitor_coverage_in(graph, tip, graph.incoming_edges(end)),
        )
    }
}

impl EdgeCondition for RelativeCoverageTipCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        // Iterative runs can contain edges of zero coverage.
        let max_coverage = Self::max_competitor_coverage(graph, edge) + 1.0;
        xmath::le(
            CoverageIndex.coverage(graph, edge),
            self.max_relative_coverage * max_coverage,
        )
    }
}

pub struct TipCondition;

impl TipCondition {
    fn is_tip(graph: &PositionGraph, vertex: VertexId) -> bool {
        TerminalVertexCondition.check(graph, vertex)
    }
}

impl EdgeCondition for TipCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        (Self::is_tip(graph, end) || Self::is_tip(graph, start))
            && graph.outgoing_edge_count(start) + graph.incoming_edge_count(end) > 2
    }
}

pub struct MismatchTipCondition {
    max_diff: f64,
}

impl MismatchTipCondition {
    pub fn new(max_diff: f64) -> Self {
        assert!(xmath::ge(max_diff, 0.0), "max_diff cannot be negative");
        Self { max_diff }
    }

    fn hamming(graph: &PositionGraph, first: EdgeId, second: EdgeId) -> usize {
        let seq1 = graph.edge_data(first).nucls();
        let seq2 = graph.edge_data(second).nucls();
        assert!(seq1.size() < seq2.size());
        (graph.master().k() as usize..seq1.size())
            .filter(|&index| seq1.get(index) != seq2.get(index))
            .count()
    }

    fn inner_check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let len = graph.edge_length(edge);
        for alt in graph.outgoing_edges(graph.edge_start(edge)) {
            if edge != alt && len < graph.edge_length(alt) {
                let bound = if xmath::ge(self.max_diff, 1.0) {
                    self.max_diff
                } else {
                    self.max_diff * len as f64
                };
                if Self::hamming(graph, edge, alt) <= xmath::round(bound) as usize {
                    return true;
                }
            }
        }
        false
    }
}

impl EdgeCondition for MismatchTipCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.inner_check(graph, edge) || self.inner_check(graph, graph.conjugate_edge(edge))
    }
}

pub struct AtCondition {
    max_at_percentage: f64,
    check_tip: bool,
}

impl AtCondition {
    pub fn new(max_at_percentage: f64, check_tip: bool) -> Self {
        Self {
            max_at_percentage,
            check_tip,
        }
    }
}

impl EdgeCondition for AtCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let k = graph.master().k() as usize;
        let edge_len = graph.edge_length(edge);
        let mut start = 0;
        let mut end = edge_len + k;
        if self.check_tip {
            if graph.is_dead_end(graph.edge_end(edge)) {
                start = k;
            } else if graph.is_dead_start(graph.edge_start(edge)) {
                end = edge_len;
            } else {
                return false;
            }
        }

        let mut counts = [0; 4];
        let sequence = graph.edge_data(edge).nucls();
        for position in start..end {
            counts[usize::from(sequence.get(position))] += 1;
        }
        let max_count = counts.into_iter().max().expect("four nucleotide counts");
        xmath::gr(
            max_count as f64,
            self.max_at_percentage * (end - start) as f64,
        )
    }
}

pub fn add_tip_condition(condition: impl EdgeCondition) -> impl Fn(&PositionGraph, EdgeId) -> bool {
    move |graph, edge| TipCondition.check(graph, edge) && condition.check(graph, edge)
}

pub struct DeadEndCondition;

impl DeadEndCondition {
    fn is_dead_end(graph: &PositionGraph, vertex: VertexId) -> bool {
        graph.is_dead_start(vertex) || graph.is_dead_end(vertex)
    }
}

impl EdgeCondition for DeadEndCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        (Self::is_dead_end(graph, end) || Self::is_dead_end(graph, start))
            && graph.outgoing_edge_count(end) + graph.incoming_edge_count(start) >= 1
    }
}

pub struct IsAllowedCondition {
    forbidden: HashSet<VertexId>,
}

impl IsAllowedCondition {
    pub fn new(forbidden: &HashSet<VertexId>) -> Self {
        Self {
            forbidden: forbidden.clone(),
        }
    }
}

impl EdgeCondition for IsAllowedCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        !self.forbidden.contains(&graph.edge_start(edge))
            && !self.forbidden.contains(&graph.edge_end(edge))
    }
}

pub fn add_dead_end_condition(
    condition: impl EdgeCondition,
) -> impl Fn(&PositionGraph, EdgeId) -> bool {
    move |graph, edge| DeadEndCondition.check(graph, edge) && condition.check(graph, edge)
}
