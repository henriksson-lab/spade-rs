// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::{binning::SoftBinsAssignment, id_map::IdMap};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};

pub type AlphaAssignment = IdMap<f64, EdgeId>;

pub trait AlphaAssigner {
    fn get_alpha_assignment(&self, origin_state: &SoftBinsAssignment) -> AlphaAssignment;
}

pub struct PropagationAssigner<'a> {
    graph: &'a Graph,
}

impl<'a> PropagationAssigner<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self { graph }
    }
}

impl AlphaAssigner for PropagationAssigner<'_> {
    fn get_alpha_assignment(&self, origin_state: &SoftBinsAssignment) -> AlphaAssignment {
        let graph = self.graph;
        let mut alpha = AlphaAssignment::new(graph.max_eid() as usize);
        for edge in graph.canonical_edges() {
            let labels = origin_state.at(edge);
            let weight = if labels.is_binned && !labels.is_repetitive {
                0.0
            } else {
                1.0
            };
            alpha.emplace(edge, weight);
            alpha.emplace(graph.conjugate_edge(edge), weight);
        }
        alpha
    }
}

pub struct CorrectionAssigner<'a> {
    graph: &'a Graph,
    distance_coeffs: Option<AlphaAssignment>,
    labeled_alpha: f64,
}

impl<'a> CorrectionAssigner<'a> {
    pub fn new(graph: &'a Graph, labeled_alpha: f64) -> Self {
        Self {
            graph,
            distance_coeffs: None,
            labeled_alpha,
        }
    }

    pub fn with_distance(
        graph: &'a Graph,
        distance_coeffs: AlphaAssignment,
        labeled_alpha: f64,
    ) -> Self {
        Self {
            graph,
            distance_coeffs: Some(distance_coeffs),
            labeled_alpha,
        }
    }
}

impl AlphaAssigner for CorrectionAssigner<'_> {
    fn get_alpha_assignment(&self, origin_state: &SoftBinsAssignment) -> AlphaAssignment {
        let graph = self.graph;
        let mut alpha = AlphaAssignment::new(graph.max_eid() as usize);
        for edge in graph.canonical_edges() {
            let labels = origin_state.at(edge);
            let weight = if labels.is_binned && !labels.is_repetitive {
                let length = graph.edge_length(edge);
                let length_coef = if length > 1000 {
                    0.0
                } else {
                    1.0 - (length as f64).ln() / 1000.0_f64.ln()
                };
                let distance_coef = self
                    .distance_coeffs
                    .as_ref()
                    .map_or(1.0, |coefficients| coefficients[edge]);
                (self.labeled_alpha + (1.0 - self.labeled_alpha) * length_coef) * distance_coef
            } else {
                1.0
            };
            alpha.emplace(edge, weight);
            alpha.emplace(graph.conjugate_edge(edge), weight);
        }
        alpha
    }
}
