// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::{
    binning::{Binning, EdgeBinning, LabelProbabilities, SoftBinsAssignment},
    binning_assignment_strategy::BinningAssignmentStrategy,
};
use crate::common::{assembly_graph::core::graph::EdgeId, math::xmath};

pub struct MajorityLengthBinningAssignmentStrategy {
    allow_multiple: bool,
}

impl MajorityLengthBinningAssignmentStrategy {
    pub fn new(allow_multiple: bool) -> Self {
        Self { allow_multiple }
    }
}

fn choose_most_probable_bins(weights: &LabelProbabilities) -> EdgeBinning {
    let best = weights.iter().map(|(_, p)| p).fold(0.0, f64::max);
    if best == 0.0 {
        return EdgeBinning::new();
    }
    weights
        .iter()
        .filter_map(|(id, p)| xmath::eq(p, best).then_some(id))
        .collect()
}

impl BinningAssignmentStrategy for MajorityLengthBinningAssignmentStrategy {
    fn allow_multiple(&self) -> bool {
        self.allow_multiple
    }

    fn assign_edge_bins(&self, soft: &SoftBinsAssignment, binning: &mut Binning<'_>) {
        for (edge, label) in soft.iter() {
            let assignment = choose_most_probable_bins(&label.labels_probabilities);
            if !assignment.is_empty() {
                binning.unbinned_edges.remove(&edge);
                binning.edges_binning.insert(edge, assignment);
            }
        }
    }

    fn assign_scaffold_bins(
        &self,
        path: &[EdgeId],
        _soft: &SoftBinsAssignment,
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
                result.add(bin, length as f64);
                total_length += length;
            }
        }
        if total_length > 0 {
            result.scale(1.0 / total_length as f64);
        }
        result
    }
}
