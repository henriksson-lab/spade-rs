// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::{
    binning::{Binning, EdgeBinning, LabelProbabilities, SoftBinsAssignment, UNBINNED},
    binning_assignment_strategy::BinningAssignmentStrategy,
};
use crate::common::{assembly_graph::core::graph::EdgeId, math::xmath};

pub struct MaxLikelihoodBinningAssignmentStrategy {
    allow_multiple: bool,
    threshold: f64,
}

impl MaxLikelihoodBinningAssignmentStrategy {
    pub fn new(allow_multiple: bool) -> Self {
        Self::with_threshold(allow_multiple, 1e-6)
    }

    pub fn with_threshold(allow_multiple: bool, threshold: f64) -> Self {
        Self {
            allow_multiple,
            threshold,
        }
    }
}

impl BinningAssignmentStrategy for MaxLikelihoodBinningAssignmentStrategy {
    fn allow_multiple(&self) -> bool {
        self.allow_multiple
    }

    fn assign_edge_bins(&self, soft: &SoftBinsAssignment, binning: &mut Binning<'_>) {
        for (edge, label) in soft.iter() {
            let mut assignment = EdgeBinning::new();
            let mut unbinned = false;
            for (index, probability) in label.labels_probabilities.iter() {
                if xmath::le(probability, self.threshold) {
                    continue;
                }
                unbinned |= index == UNBINNED && xmath::gr(probability, 0.5);
                assignment.insert(index);
            }
            if !assignment.is_empty() && !unbinned {
                binning.unbinned_edges.remove(&edge);
                binning.edges_binning.insert(edge, assignment);
            }
        }
    }

    fn assign_scaffold_bins(
        &self,
        path: &[EdgeId],
        soft: &SoftBinsAssignment,
        binning: &Binning<'_>,
    ) -> LabelProbabilities {
        let mut result = LabelProbabilities::new(binning.bins().len());
        let mut total_length = 0;
        for &edge in path {
            if binning.unbinned_edges().contains(&edge) {
                continue;
            }

            let length = binning.graph().edge_length(edge);
            for &bin in &binning.edges_binning()[&edge] {
                let weight = soft.at(edge).labels_probabilities.get(bin);
                result.add(bin, length as f64 * weight);
            }
            total_length += length;
        }

        if total_length > 0 {
            result.scale(1.0 / total_length as f64);
        }
        result.retain(|weight| !xmath::le(weight, self.threshold));
        result
    }
}
