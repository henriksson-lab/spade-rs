// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::math::xmath::{gr, ls, round};

use super::data_divider::DataDivider;
use super::distance_estimation::{
    AbstractDistanceEstimator, Buffer, DistanceGraph, EstimHist, GraphDistanceFinder, InHistogram,
    LengthMap,
};
use super::histogram::RawHistogram;
use super::index_point::{Point, rounded_d};
use super::pair_info_filters::AbstractPairInfoChecker;
use super::paired_info::{PairedInfoIndex, UnclusteredPairedInfoIndex};
use super::paired_info_buffer::{EdgePair, is_canonical};
use super::peak_finder::PeakFinder;
use super::weighted_distance_estimation::WeightedDistanceEstimator;

#[derive(Clone, Copy)]
pub struct SmoothingParameters {
    pub threshold: usize,
    pub range_coeff: f64,
    pub delta_coeff: f64,
    pub cutoff: usize,
    pub min_peak_points: usize,
    pub percentage: f64,
    pub derivative_threshold: f64,
}

pub struct SmoothingDistanceEstimator<'a, F> {
    base: WeightedDistanceEstimator<'a, F>,
    parameters: SmoothingParameters,
    gap_distances: AtomicUsize,
}

impl<'a, F: Fn(i32) -> f64 + Sync> SmoothingDistanceEstimator<'a, F> {
    const OVERLAP_TOLERANCE: i64 = 1000;

    pub fn new(
        graph: &'a DistanceGraph,
        histogram: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        weight: F,
        linkage_distance: usize,
        max_distance: usize,
        parameters: SmoothingParameters,
    ) -> Self {
        Self {
            base: WeightedDistanceEstimator::new(
                graph,
                histogram,
                distance_finder,
                checker,
                weight,
                linkage_distance,
                max_distance,
            ),
            parameters,
            gap_distances: AtomicUsize::new(0),
        }
    }

    pub fn gap_distances(&self) -> usize {
        self.gap_distances.load(Ordering::Relaxed)
    }

    pub fn estimate_edge_pair_distances(
        &self,
        _: EdgePair,
        _: &InHistogram<'_>,
        _: &[usize],
    ) -> io::Result<EstimHist> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "smoothing distance estimation is supported for gaps only",
        ))
    }

    fn find_edge_pair_distances(&self, pair: EdgePair, raw_hist: &RawHistogram) -> EstimHist {
        let first = self.graph().edge_length(pair.0) as i64;
        let second = self.graph().edge_length(pair.1) as i64;
        let data: RawHistogram = raw_hist
            .iter()
            .copied()
            .filter(|point| {
                let distance = i64::from(rounded_d(point));
                let paired_span = 2 * distance + second;
                // Native math::ge(long, long) treats nonnegative lengths within four units as equal.
                let spans_first =
                    paired_span >= first || (paired_span >= 0 && first - paired_span <= 4);
                spans_first && distance + Self::OVERLAP_TOLERANCE >= first
            })
            .collect();
        let picture_weight = data.iter().map(|point| f64::from(point.weight)).sum();
        if ls(picture_weight, 3.0f64) {
            return Vec::new();
        }

        let divider = DataDivider::new(
            self.parameters.threshold,
            data.iter().copied().map(Point::from).collect(),
        );
        let mut infos = Vec::with_capacity(data.size());
        let clusters = divider.divide_and_smooth_data(pair, &mut infos, &self.base.weight);
        let mut result = Vec::new();
        for cluster in clusters {
            if cluster.len() <= self.parameters.min_peak_points {
                continue;
            }
            let length = infos[cluster.end - 1].rounded_d() - infos[cluster.start].rounded_d() + 1;
            let range = round(f64::from(length) * self.parameters.range_coeff) as usize;
            let delta = round(f64::from(length) * self.parameters.delta_coeff) as usize;
            let mut finder = PeakFinder::new(
                &infos,
                cluster.start,
                cluster.end,
                range,
                delta,
                self.parameters.percentage,
                self.parameters.derivative_threshold,
            );
            finder.fft_smoothing(self.parameters.cutoff as f64);
            let peaks = finder.list_peaks();
            if let Some(peak) = strongest_peak(&peaks) {
                result.push(peak);
            }
        }

        let Some((_, max_weight)) = strongest_peak(&result) else {
            return result;
        };
        result.retain(|&(_, weight)| weight > 0.5 * max_weight);
        result
    }

    pub fn process_edge(&self, first: EdgeId, index: &UnclusteredPairedInfoIndex, result: &Buffer) {
        let mut second_edges: LengthMap = index
            .get_half(self.graph(), first)
            .iter()
            .map(|(edge, _)| (edge, Vec::new()))
            .collect();
        self.base
            .base
            .fill_graph_distances_lengths(first, &mut second_edges);

        for (second, forward) in second_edges {
            let pair = (first, second);
            assert!(is_canonical(self.graph(), pair));
            let mut hist = index.get(self.graph(), first, second).unwrap();
            self.extend_info_right(first, second, &mut hist, 1000);
            let estimated = if forward.is_empty() {
                let values = self.find_edge_pair_distances(pair, &hist);
                self.gap_distances.fetch_add(1, Ordering::Relaxed);
                values
            } else {
                Vec::new()
            };
            let clustered = self.base.base.cluster_result(pair, &estimated);
            self.base.base.add_to_result(&clustered, pair, result);
        }
    }

    pub fn is_tip_tip(&self, first: EdgeId, second: EdgeId) -> bool {
        let graph = self.graph();
        let end = graph.edge_end(first);
        let start = graph.edge_start(second);
        graph.outgoing_edge_count(end) == 0
            && graph.incoming_edge_count(end) == 1
            && graph.incoming_edge_count(start) == 0
            && graph.outgoing_edge_count(start) == 1
    }

    fn extend_info_right(
        &self,
        first: EdgeId,
        second: EdgeId,
        hist: &mut RawHistogram,
        max_shift: usize,
    ) {
        self.extend_right_dfs(first, second, hist, 0, max_shift, &mut Vec::new());
    }

    fn merge_into(what: &InHistogram<'_>, target: &mut RawHistogram, shift: i32) {
        let (Some(first), Some(last)) = (what.min(), what.max()) else {
            return;
        };
        let existing = target.as_slice().first().zip(target.as_slice().last());
        if existing.is_none_or(|(left, right)| {
            ls(f32::from(right.d), f32::from(first.d) + shift as f32)
                || gr(f32::from(left.d), f32::from(last.d) + shift as f32)
        }) {
            for mut point in what.iter() {
                point.d += f64::from(shift);
                target.insert(point);
            }
            return;
        }

        for mut point in what.iter() {
            point.d += f64::from(shift);
            let bound = target.lower_bound(&point);
            if let Some(original) = target
                .as_slice()
                .get(bound)
                .filter(|&&other| point == other)
            {
                point.weight += f64::from(original.weight);
                target.erase(&point);
                target.insert(point);
            } else {
                target.insert_with_hint(bound, point);
            }
        }
    }

    fn extend_right_dfs(
        &self,
        first: EdgeId,
        current: EdgeId,
        hist: &mut RawHistogram,
        shift: i32,
        max_shift: usize,
        active: &mut Vec<(EdgeId, i32)>,
    ) {
        let graph = self.graph();
        let end = graph.edge_end(current);
        if current == first
            || graph.incoming_edge_count(end) > 1
            || active.contains(&(current, shift))
        {
            return;
        }

        active.push((current, shift));
        let next_shift = shift.wrapping_sub(graph.edge_length(current) as i32);
        for next in graph.outgoing_edges(end) {
            let next_hist = self.base.base.index().get(graph, first, next);
            if shift.wrapping_neg() < max_shift as i32 {
                self.extend_right_dfs(first, next, hist, next_shift, max_shift, active);
            }
            Self::merge_into(&next_hist, hist, next_shift);
        }
        active.pop();
    }
}

impl<F: Fn(i32) -> f64 + Sync> AbstractDistanceEstimator for SmoothingDistanceEstimator<'_, F> {
    fn estimate(&self, result: &mut PairedInfoIndex, threads: usize) {
        self.base
            .base
            .estimate_with(result, threads, |edge, input, result| {
                self.process_edge(edge, input, result);
            });
    }

    fn name(&self) -> &'static str {
        "SMOOTHING"
    }

    fn graph(&self) -> &DistanceGraph {
        self.base.graph()
    }
}

fn strongest_peak(estimated: &[(i32, f64)]) -> Option<(i32, f64)> {
    let (&first, remaining) = estimated.split_first()?;
    let mut strongest = first;
    for &peak in remaining {
        if ls(strongest.1, peak.1) {
            strongest = peak;
        }
    }
    Some(strongest)
}
