// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::{
    assembly_graph::core::graph::Graph,
    configs::distance_estimation::{DistanceEstimatorConfig, SmoothingDistanceEstimatorConfig},
    library::{library::SequencingLibrary, library_data::LibraryData},
    math::xmath::round,
    paired_info::{
        distance_estimation::{DistanceEstimator, GraphDistanceFinder},
        distance_estimation_utils::refine_paired_info,
        pair_info_filters::PairInfoWeightChecker,
        pair_info_improver::PairInfoImprover,
        paired_info::{PairedInfoIndex, UnclusteredPairedInfoIndex},
        smoothing_distance_estimation::{SmoothingDistanceEstimator, SmoothingParameters},
        weights::WeightDeWrapper,
    },
};

use super::{super::pipeline::partask_mpi::World, distance_estimation::DistanceEstimatorMpi};

type SequencingLib = SequencingLibrary<LibraryData>;

pub fn estimate_paired_distances_mpi(
    world: &World,
    clustered: &mut PairedInfoIndex,
    graph: &Graph,
    library: &SequencingLib,
    paired: &UnclusteredPairedInfoIndex,
    max_repeat_length: usize,
    config: &DistanceEstimatorConfig,
    threads: usize,
) -> io::Result<()> {
    let lib = library.data();
    let variance = lib.insert_size_deviation;
    let finder = GraphDistanceFinder::new(
        graph,
        round(lib.mean_insert_size) as usize,
        lib.unmerged_read_length,
        variance as usize,
    );
    let checker = PairInfoWeightChecker::new(graph, config.clustered_filter_threshold);
    let estimator = DistanceEstimator::new(
        graph,
        paired,
        &finder,
        &checker,
        (config.linkage_distance_coeff * variance) as usize,
        (config.max_distance_coeff * variance) as usize,
    );
    DistanceEstimatorMpi::new(world, graph).estimate(clustered, threads, |edge, output| {
        estimator.process_edge(edge, paired, output);
    })?;
    refine_paired_info(clustered, graph);
    PairInfoImprover::new(graph, clustered, library, max_repeat_length)
        .improve_paired_info(threads);
    Ok(())
}

pub fn estimate_scaffolding_distances_mpi(
    world: &World,
    scaffolding: &mut PairedInfoIndex,
    graph: &Graph,
    library: &SequencingLib,
    paired: &UnclusteredPairedInfoIndex,
    smoothing: &SmoothingDistanceEstimatorConfig,
    config: &DistanceEstimatorConfig,
    threads: usize,
) -> io::Result<()> {
    let lib = library.data();
    if lib.insert_size_distribution.is_empty() {
        return Ok(());
    }

    let variance = lib.insert_size_deviation;
    let finder = GraphDistanceFinder::new(
        graph,
        round(lib.mean_insert_size) as usize,
        lib.unmerged_read_length,
        variance as usize,
    );
    let wrapper = WeightDeWrapper::new(&lib.insert_size_distribution, lib.mean_insert_size);
    let checker = PairInfoWeightChecker::new(graph, 0.0);
    let estimator = SmoothingDistanceEstimator::new(
        graph,
        paired,
        &finder,
        &checker,
        |distance| wrapper.count_weight(distance),
        (config.linkage_distance_coeff * variance) as usize,
        (config.max_distance_coeff_scaff * variance) as usize,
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
    DistanceEstimatorMpi::new(world, graph).estimate(scaffolding, threads, |edge, output| {
        estimator.process_edge(edge, paired, output);
    })
}
