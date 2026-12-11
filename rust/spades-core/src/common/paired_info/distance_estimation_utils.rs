// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::configs::distance_estimation::{
    DistanceEstimatorConfig, SmoothingDistanceEstimatorConfig,
};
use crate::common::library::library::SequencingLibrary;
use crate::common::library::library_data::LibraryData;
use crate::common::math::xmath::{eq, le, round};
use crate::common::utils::perf::serial_time_trace::scope;

use super::distance_estimation::{
    AbstractDistanceEstimator, DistanceEstimator, DistanceGraph, GraphDistanceFinder,
};
use super::index_point::Point;
use super::pair_info_filters::{AbstractPairInfoChecker, PairInfoWeightChecker};
use super::pair_info_improver::PairInfoImprover;
use super::paired_info::{PairedInfoIndex, UnclusteredPairedInfoIndex};
use super::paired_info_helpers::pairs;
use super::smoothing_distance_estimation::{SmoothingDistanceEstimator, SmoothingParameters};
use super::weights::WeightDeWrapper;

type SequencingLib = SequencingLibrary<LibraryData>;

pub trait AbstractDistanceEstimatorFabric {
    fn get_distance_estimator<'a>(
        &self,
        graph: &'a DistanceGraph,
        index: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        linkage_distance: usize,
        max_distance: usize,
    ) -> Box<dyn AbstractDistanceEstimator + 'a>;
}

pub struct DistanceEstimatorFabric;

impl AbstractDistanceEstimatorFabric for DistanceEstimatorFabric {
    fn get_distance_estimator<'a>(
        &self,
        graph: &'a DistanceGraph,
        index: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        linkage_distance: usize,
        max_distance: usize,
    ) -> Box<dyn AbstractDistanceEstimator + 'a> {
        Box::new(DistanceEstimator::new(
            graph,
            index,
            distance_finder,
            checker,
            linkage_distance,
            max_distance,
        ))
    }
}

pub trait AbstractScaffoldDistanceEstimatorFabric {
    fn get_distance_estimator<'a>(
        &self,
        graph: &'a DistanceGraph,
        index: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        weight: &'a (dyn Fn(i32) -> f64 + Sync),
        linkage_distance: usize,
        max_distance: usize,
        parameters: SmoothingParameters,
    ) -> Box<dyn AbstractDistanceEstimator + 'a>;
}

pub struct ScaffoldDistanceEstimatorFabric;

impl AbstractScaffoldDistanceEstimatorFabric for ScaffoldDistanceEstimatorFabric {
    fn get_distance_estimator<'a>(
        &self,
        graph: &'a DistanceGraph,
        index: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        weight: &'a (dyn Fn(i32) -> f64 + Sync),
        linkage_distance: usize,
        max_distance: usize,
        parameters: SmoothingParameters,
    ) -> Box<dyn AbstractDistanceEstimator + 'a> {
        Box::new(SmoothingDistanceEstimator::new(
            graph,
            index,
            distance_finder,
            checker,
            weight,
            linkage_distance,
            max_distance,
            parameters,
        ))
    }
}

pub fn estimate_with_estimator(
    clustered: &mut PairedInfoIndex,
    estimator: &dyn AbstractDistanceEstimator,
    threads: usize,
) {
    let _trace = scope("EstimateWithEstimator", "");
    estimator.estimate(clustered, threads);
}

pub fn refine_paired_info(clustered: &mut PairedInfoIndex, graph: &DistanceGraph) {
    let edge_pairs: Vec<_> = pairs(clustered, graph).map(|(pair, _)| pair).collect();
    for (first, second) in edge_pairs {
        let infos = clustered.get(graph, first, second).unwrap();
        let Some((previous, others)) = infos.as_slice().split_first() else {
            continue;
        };
        let Some(index) = others.iter().position(|point| {
            le(
                (f32::from(point.d) - f32::from(previous.d)).abs(),
                point.var + previous.var,
            )
        }) else {
            continue;
        };

        let mut total_weight = f64::from(previous.weight);
        for (i, point) in others.iter().enumerate().skip(index) {
            total_weight += f64::from(point.weight);
            if eq(f32::from(point.d) + f32::from(previous.d), 0.0) {
                for &removed in &infos.as_slice()[..=i + 1] {
                    clustered.remove_point(graph, first, second, removed);
                }
                let variance = f32::from(point.d) + point.var;
                clustered.add(
                    graph,
                    first,
                    second,
                    Point::new(0.0f32, total_weight, variance),
                );
                break;
            }
        }
    }
}

pub fn estimate_scaffolding_distances_inner(
    scaffolding: &mut PairedInfoIndex,
    graph: &Graph,
    library: &SequencingLib,
    paired: &UnclusteredPairedInfoIndex,
    smoothing: &SmoothingDistanceEstimatorConfig,
    config: &DistanceEstimatorConfig,
    fabric: &dyn AbstractScaffoldDistanceEstimatorFabric,
    threads: usize,
) {
    let lib = library.data();
    if lib.insert_size_distribution.is_empty() {
        return;
    }
    let variance = lib.insert_size_deviation;
    let finder = GraphDistanceFinder::new(
        graph,
        round(lib.mean_insert_size) as usize,
        lib.unmerged_read_length,
        variance as usize,
    );
    let linkage_distance = (config.linkage_distance_coeff * variance) as usize;
    let max_distance = (config.max_distance_coeff_scaff * variance) as usize;
    let wrapper = WeightDeWrapper::new(&lib.insert_size_distribution, lib.mean_insert_size);
    let weight = |distance| wrapper.count_weight(distance);
    let checker = PairInfoWeightChecker::new(graph, 0.0);
    let estimator = fabric.get_distance_estimator(
        graph,
        paired,
        &finder,
        &checker,
        &weight,
        linkage_distance,
        max_distance,
        SmoothingParameters {
            threshold: smoothing.threshold,
            range_coeff: smoothing.range_coeff,
            delta_coeff: smoothing.delta_coeff,
            cutoff: smoothing.cutoff,
            min_peak_points: smoothing.min_peak_points,
            percentage: smoothing.percentage,
            derivative_threshold: smoothing.derivative_threshold,
        },
    );
    estimate_with_estimator(scaffolding, estimator.as_ref(), threads);
}

pub fn estimate_paired_distances_inner(
    clustered: &mut PairedInfoIndex,
    graph: &Graph,
    library: &SequencingLib,
    paired: &UnclusteredPairedInfoIndex,
    max_repeat_length: usize,
    config: &DistanceEstimatorConfig,
    fabric: &dyn AbstractDistanceEstimatorFabric,
    threads: usize,
) {
    let lib = library.data();
    let variance = lib.insert_size_deviation;
    let finder = GraphDistanceFinder::new(
        graph,
        round(lib.mean_insert_size) as usize,
        lib.unmerged_read_length,
        variance as usize,
    );
    let linkage_distance = (config.linkage_distance_coeff * variance) as usize;
    let max_distance = (config.max_distance_coeff * variance) as usize;
    let checker = PairInfoWeightChecker::new(graph, config.clustered_filter_threshold);

    let estimator = fabric.get_distance_estimator(
        graph,
        paired,
        &finder,
        &checker,
        linkage_distance,
        max_distance,
    );
    estimate_with_estimator(clustered, estimator.as_ref(), threads);
    refine_paired_info(clustered, graph);
    PairInfoImprover::new(graph, clustered, library, max_repeat_length)
        .improve_paired_info(threads);
}

pub fn estimate_scaffolding_distances(
    scaffolding: &mut PairedInfoIndex,
    graph: &Graph,
    library: &SequencingLib,
    paired: &UnclusteredPairedInfoIndex,
    smoothing: &SmoothingDistanceEstimatorConfig,
    config: &DistanceEstimatorConfig,
    threads: usize,
) {
    let _trace = scope("EstimateScaffoldingDistances", "");
    estimate_scaffolding_distances_inner(
        scaffolding,
        graph,
        library,
        paired,
        smoothing,
        config,
        &ScaffoldDistanceEstimatorFabric,
        threads,
    );
}

pub fn estimate_paired_distances(
    clustered: &mut PairedInfoIndex,
    graph: &Graph,
    library: &SequencingLib,
    paired: &UnclusteredPairedInfoIndex,
    max_repeat_length: usize,
    config: &DistanceEstimatorConfig,
    threads: usize,
) {
    let _trace = scope("EstimatePairedDistances", "");
    estimate_paired_distances_inner(
        clustered,
        graph,
        library,
        paired,
        max_repeat_length,
        config,
        &DistanceEstimatorFabric,
        threads,
    );
}
