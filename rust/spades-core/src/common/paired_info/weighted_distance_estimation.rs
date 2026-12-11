// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::math::xmath::{eq, gr, le, ls};

use super::distance_estimation::{
    AbstractDistanceEstimator, Buffer, DistanceEstimator, DistanceGraph, EstimHist,
    GraphDistanceFinder, InHistogram,
};
use super::index_point::rounded_d;
use super::pair_info_filters::AbstractPairInfoChecker;
use super::paired_info::{PairedInfoIndex, UnclusteredPairedInfoIndex};
use super::paired_info_buffer::EdgePair;

pub struct WeightedDistanceEstimator<'a, F> {
    pub(super) base: DistanceEstimator<'a>,
    pub(super) weight: F,
}

impl<'a, F: Fn(i32) -> f64 + Sync> WeightedDistanceEstimator<'a, F> {
    pub fn new(
        graph: &'a DistanceGraph,
        histogram: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        weight: F,
        linkage_distance: usize,
        max_distance: usize,
    ) -> Self {
        Self {
            base: DistanceEstimator::new(
                graph,
                histogram,
                distance_finder,
                checker,
                linkage_distance,
                max_distance,
            ),
            weight,
        }
    }

    pub fn estimate_edge_pair_distances(
        &self,
        pair: EdgePair,
        histogram: &InHistogram<'_>,
        raw_forward: &[usize],
    ) -> EstimHist {
        let (Some(minimum), Some(maximum)) = (histogram.min(), histogram.max()) else {
            return Vec::new();
        };
        let maximum_distance = f32::from(self.base.max_distance());
        let min_d = rounded_d(&minimum).wrapping_sub(maximum_distance as i32);
        let max_d = rounded_d(&maximum).wrapping_add(maximum_distance as i32);
        let forward: Vec<i32> = raw_forward
            .iter()
            .map(|&distance| distance as i32)
            .filter(|&distance| (min_d..=max_d).contains(&distance))
            .collect();
        if forward.is_empty() {
            return Vec::new();
        }

        let first_length = self.graph().edge_length(pair.0) as f32;
        let second_length = self.graph().edge_length(pair.1) as f32;
        let mut current = 0;
        let mut weights = vec![0.0; forward.len()];
        for point in histogram.iter() {
            let distance = f32::from(point.d);
            if le(2.0 * distance + second_length, first_length) {
                continue;
            }

            while current + 1 < forward.len() && (forward[current + 1] as f32) < distance {
                current += 1;
            }

            let rounded = rounded_d(&point);
            let weight = f64::from(point.weight);
            let mut add_weight = |index: usize, scale: f64| {
                if le((forward[index] as f32 - distance).abs(), maximum_distance) {
                    weights[index] +=
                        weight * scale * (self.weight)(forward[index].wrapping_sub(rounded));
                }
            };
            let current_diff = distance - forward[current] as f32;
            if let Some(&next) = forward.get(current + 1) {
                let next_diff = next as f32 - distance;
                if ls(next_diff, current_diff) {
                    current += 1;
                    add_weight(current, 1.0);
                    continue;
                }
                if eq(next_diff, current_diff) {
                    add_weight(current, 0.5);
                    current += 1;
                    add_weight(current, 0.5);
                    continue;
                }
            }
            add_weight(current, 1.0);
        }

        forward
            .into_iter()
            .zip(weights)
            .filter(|&(_, weight)| gr(weight, 0.0))
            .collect()
    }

    pub fn process_edge(&self, edge: EdgeId, index: &UnclusteredPairedInfoIndex, result: &Buffer) {
        self.base
            .process_edge_with(edge, index, result, |pair, hist, forward| {
                self.estimate_edge_pair_distances(pair, hist, forward)
            });
    }
}

impl<F: Fn(i32) -> f64 + Sync> AbstractDistanceEstimator for WeightedDistanceEstimator<'_, F> {
    fn estimate(&self, result: &mut PairedInfoIndex, threads: usize) {
        self.base
            .estimate_with(result, threads, |edge, index, result| {
                self.process_edge(edge, index, result);
            });
    }

    fn name(&self) -> &'static str {
        "WEIGHTED"
    }

    fn graph(&self) -> &DistanceGraph {
        self.base.graph()
    }
}
