// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::{assembly_graph::core::graph::EdgeId, math::xmath};

use super::binning::{BinId, Binning, LabelProbabilities, SoftBinsAssignment, weight_order};

pub trait BinningAssignmentStrategy: Sync {
    fn allow_multiple(&self) -> bool;

    fn assign_edge_bins(&self, soft: &SoftBinsAssignment, binning: &mut Binning<'_>);

    fn assign_scaffold_bins(
        &self,
        path: &[EdgeId],
        soft: &SoftBinsAssignment,
        binning: &Binning<'_>,
    ) -> LabelProbabilities;

    fn choose_major_bins_for_path(
        &self,
        path: &[EdgeId],
        soft: &SoftBinsAssignment,
        binning: &Binning<'_>,
    ) -> Vec<BinId> {
        self.choose_major_bins(
            &self.assign_scaffold_bins(path, soft, binning),
            soft,
            binning,
        )
    }

    fn choose_major_bins(
        &self,
        bins_weights: &LabelProbabilities,
        _soft: &SoftBinsAssignment,
        _binning: &Binning<'_>,
    ) -> Vec<BinId> {
        if self.allow_multiple() {
            let sum = bins_weights.sum();
            let mut weights: Vec<_> = bins_weights.iter().collect();
            weights.sort_by(weight_order);
            let mut answer = Vec::new();
            let mut cumulative = 0.0;
            let mut prior = 0.0;
            for (bin, weight) in weights {
                if prior > 0.0 && weight < 0.33 * prior {
                    break;
                }
                answer.push(bin);
                cumulative += weight;
                if cumulative >= 0.95 * sum && !xmath::eq(weight, prior) {
                    break;
                }
                prior = weight;
            }
            answer
        } else {
            let mut best = f64::NEG_INFINITY;
            let mut present = false;
            for (_, probability) in bins_weights.iter() {
                if !xmath::le(probability, best) {
                    best = probability;
                    present = true;
                }
            }
            if !present {
                return Vec::new();
            }
            bins_weights
                .iter()
                .find(|&(_, probability)| xmath::eq(probability, best))
                .map(|(bin, _)| bin)
                .into_iter()
                .collect()
        }
    }
}
