// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::bidirectional_path::{BidirectionalPath, PathGraph};

use super::super::extension_chooser::{
    EdgeContainer, ExtensionChooser, ExtensionChooserBase, ScaffoldingExtensionChooser,
};
use super::super::scaff_supplementary::ScaffoldingUniqueEdgeStorage;
use super::super::weight_counter::{EdgeWithDistance, SharedWeightCounter};
use super::connection_condition2015::{
    AssemblyGraphConnectionCondition, ConnectionCondition, SharedConnectionCondition,
};

pub struct ExtensionChooser2015<'a> {
    base: ScaffoldingExtensionChooser<'a>,
    graph: &'a PathGraph,
    library: SharedConnectionCondition<'a>,
    unique_edges: &'a ScaffoldingUniqueEdgeStorage,
    graph_connection: AssemblyGraphConnectionCondition<'a>,
    use_graph_connectivity: bool,
    relative_weight_threshold: f64,
    k: i32,
}

impl<'a> ExtensionChooser2015<'a> {
    const MIN_N_QUANTITY: i32 = 10;
    const ABSOLUTE_WEIGHT_THRESHOLD: f64 = 2.0;
    const GRAPH_CONNECTION_BONUS: f64 = 2.0;

    pub fn new(
        graph: &'a Graph,
        weight_counter: Option<SharedWeightCounter<'a>>,
        condition: SharedConnectionCondition<'a>,
        unique_edges: &'a ScaffoldingUniqueEdgeStorage,
        clustered_weight_threshold: f64,
        is_scatter_coeff: f64,
        relative_weight_threshold: f64,
        use_graph_connectivity: bool,
    ) -> Self {
        Self {
            base: ScaffoldingExtensionChooser::with_optional_counter(
                graph,
                weight_counter,
                clustered_weight_threshold,
                is_scatter_coeff,
                0.0,
            ),
            graph,
            k: graph.k() as i32,
            library: condition,
            unique_edges,
            relative_weight_threshold,
            graph_connection: AssemblyGraphConnectionCondition::new(
                graph,
                unique_edges.min_length().saturating_mul(2),
                unique_edges,
            ),
            use_graph_connectivity,
        }
    }

    fn find_last_unique_in_path(&self, path: &BidirectionalPath) -> Option<(EdgeId, usize)> {
        (0..path.size()).rev().find_map(|index| {
            let edge = path.at(index);
            self.unique_edges.is_unique(edge).then_some((edge, index))
        })
    }

    fn find_next_unique_edge(&self, from: EdgeId) -> EdgeContainer {
        assert!(self.unique_edges.is_unique(from));
        let candidates = self.library.connected_with_unique(from, self.unique_edges);
        let mut weighted = Vec::new();
        for (edge, mut weight) in candidates {
            if weight < Self::ABSOLUTE_WEIGHT_THRESHOLD {
                continue;
            }

            let gap = self.library.get_median_gap(from, edge);
            if self.use_graph_connectivity
                && self
                    .graph_connection
                    .connected_with(from)
                    .contains_key(&edge)
            {
                weight *= Self::GRAPH_CONNECTION_BONUS;
            }
            weighted.push((weight, edge, gap));
        }
        weighted.sort_by(|first, second| {
            second
                .0
                .partial_cmp(&first.0)
                .unwrap_or(Ordering::Equal)
                .then_with(|| second.1.cmp(&first.1))
                .then_with(|| second.2.cmp(&first.2))
        });

        let mut result = Vec::new();
        for (index, &(weight, edge, gap)) in weighted.iter().enumerate() {
            if index != 0 && weight * self.relative_weight_threshold <= weighted[index - 1].0 {
                break;
            }
            result.push(EdgeWithDistance::new(edge, gap, None));
        }
        result
    }

    pub fn insert_additional_gaps(&self, result: &mut [EdgeWithDistance]) {
        for edge in result {
            edge.distance = edge.distance.max(Self::MIN_N_QUANTITY + self.k);
        }
    }
}

impl<'a> ExtensionChooser<'a> for ExtensionChooser2015<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        self.base.base()
    }

    fn filter(&self, path: &BidirectionalPath, _: &[EdgeWithDistance]) -> EdgeContainer {
        let Some((last, index)) = self.find_last_unique_in_path(path) else {
            return Vec::new();
        };
        let mut result = self.find_next_unique_edge(last);
        if let [next] = result.as_mut_slice() {
            let tail = path
                .length_at(index)
                .wrapping_sub(self.graph.edge_length(last)) as i32;
            next.distance = next.distance.wrapping_sub(tail);
            let backward = self.find_next_unique_edge(self.graph.conjugate_edge(next.edge));
            if backward.len() != 1 || self.graph.conjugate_edge(backward[0].edge) != last {
                result.clear();
            }
        }
        self.insert_additional_gaps(&mut result);
        result
    }
}
