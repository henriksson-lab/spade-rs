// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::{
    assembly_graph::{
        core::graph::Graph,
        graph_support::{
            basic_edge_conditions::{
                CoverageUpperBound, EdgeCondition, LengthUpperBound,
                add_alternatives_presence_condition,
            },
            comparators::CoverageComparator,
            detail_coverage::FlankingCoverage,
            edge_removal::EdgeRemovalHandler,
            graph_processing_algorithm::EdgeRemovingAlgorithm,
            parallel_processing::AlgorithmRunningHelper,
        },
        index::edge_position_index::PositionGraph,
        paths::path_finders::PlausiblePathFinder,
    },
    modules::simplification::{
        erroneous_connection_remover::{
            AdditionalMdaThornCondition, HiddenEcRemover, TopologicalThornCondition,
        },
        topological_edge_conditions::{
            DefaultUniquenessPlausabilityCondition, MultiplicityCountingCondition,
            PredicateUniquenessPlausabilityCondition, make_path_length_lower_bound,
            unique_path_length_lower_bound,
        },
    },
};

use super::simplification_settings::{LengthThresholdFinder, SimplifInfoContainer};

#[derive(Clone, Copy, Default)]
pub struct TopologyBasedEcRemoverConfig {
    pub max_ec_length_coefficient: usize,
    pub uniqueness_length: usize,
    pub plausibility_length: usize,
}

#[derive(Clone, Copy, Default)]
pub struct InterstrandEcRemoverConfig {
    pub max_ec_length_coefficient: usize,
    pub uniqueness_length: usize,
    pub span_distance: usize,
}

#[derive(Clone, Copy, Default)]
pub struct TrBasedEcRemoverConfig {
    pub max_ec_length_coefficient: usize,
    pub uniqueness_length: usize,
    pub unreliable_coverage: f64,
}

#[derive(Clone, Copy, Default)]
pub struct HiddenEcRemoverConfig {
    pub enabled: bool,
    pub uniqueness_length: usize,
    pub unreliability_threshold: f64,
    pub relative_threshold: f64,
}

pub fn remove_erroneous_edges_in_coverage_order(
    graph: &mut Graph,
    condition: impl EdgeCondition,
    max_coverage: f64,
    removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
) -> bool {
    EdgeRemovingAlgorithm::new(add_alternatives_presence_condition(condition), false).run(
        graph,
        CoverageComparator::priority,
        CoverageUpperBound::new(max_coverage),
        removal_handler,
    )
}

pub fn remove_erroneous_edges_in_length_order(
    graph: &mut Graph,
    condition: impl EdgeCondition,
    max_length: usize,
    removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
) -> bool {
    EdgeRemovingAlgorithm::new(add_alternatives_presence_condition(condition), false).run(
        graph,
        PositionGraph::edge_length,
        LengthUpperBound::new(max_length),
        removal_handler,
    )
}

pub fn topology_remove_erroneous_edges(
    graph: &mut Graph,
    config: TopologyBasedEcRemoverConfig,
    removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
) -> bool {
    let max_length = LengthThresholdFinder::max_erroneous_connection_length(
        graph.k() as usize,
        config.max_ec_length_coefficient,
    );
    let condition = DefaultUniquenessPlausabilityCondition::new(
        config.uniqueness_length,
        config.plausibility_length,
    );
    remove_erroneous_edges_in_length_order(graph, condition, max_length, removal_handler)
}

pub fn multiplicity_counting_remove_erroneous_edges(
    graph: &mut Graph,
    config: TopologyBasedEcRemoverConfig,
    removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
) -> bool {
    let max_length = LengthThresholdFinder::max_erroneous_connection_length(
        graph.k() as usize,
        config.max_ec_length_coefficient,
    );
    let plausible_length = make_path_length_lower_bound(
        PlausiblePathFinder::new(config.plausibility_length.wrapping_mul(2)),
        config.plausibility_length,
    );
    let condition = MultiplicityCountingCondition::new(config.uniqueness_length, plausible_length);
    remove_erroneous_edges_in_length_order(graph, condition, max_length, removal_handler)
}

pub fn remove_thorns(
    graph: &mut Graph,
    config: InterstrandEcRemoverConfig,
    removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
) -> bool {
    let max_length = LengthThresholdFinder::max_erroneous_connection_length(
        graph.k() as usize,
        config.max_ec_length_coefficient,
    );
    let length = LengthUpperBound::new(max_length);
    let mda = AdditionalMdaThornCondition::new(config.uniqueness_length);
    let topology = TopologicalThornCondition::new(config.span_distance, usize::MAX);
    let condition = |graph: &PositionGraph, edge| {
        length.check(graph, edge) && mda.check(graph, edge) && topology.check(graph, edge)
    };
    remove_erroneous_edges_in_coverage_order(graph, condition, f64::MAX, removal_handler)
}

pub fn topology_reliability_remove_erroneous_edges(
    graph: &mut Graph,
    config: TrBasedEcRemoverConfig,
    removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
) -> bool {
    let max_length = LengthThresholdFinder::max_erroneous_connection_length(
        graph.k() as usize,
        config.max_ec_length_coefficient,
    );
    let coverage = CoverageUpperBound::new(config.unreliable_coverage);
    let uniqueness = PredicateUniquenessPlausabilityCondition::new(
        unique_path_length_lower_bound(config.uniqueness_length),
        |_: &PositionGraph, _| true,
    );
    let condition =
        |graph: &PositionGraph, edge| coverage.check(graph, edge) && uniqueness.check(graph, edge);
    remove_erroneous_edges_in_length_order(graph, condition, max_length, removal_handler)
}

pub fn remove_hidden_ec(
    graph: &mut Graph,
    flanking_coverage: FlankingCoverage,
    config: HiddenEcRemoverConfig,
    info: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'_>>>,
) -> bool {
    if !config.enabled {
        return false;
    }
    let mut remover = HiddenEcRemover::new(
        graph,
        info.parallel_chunks(),
        flanking_coverage,
        config.uniqueness_length,
        config.unreliability_threshold,
        info.detected_coverage_bound(),
        config.relative_threshold,
        removal_handler,
    );
    AlgorithmRunningHelper::looped_run(graph, &mut remover, 1, usize::MAX, false, true, 1.0) > 0
}

#[derive(Clone, Copy, Default)]
pub struct MaxFlowEcRemoverConfig {
    pub enabled: bool,
    pub max_ec_length_coefficient: usize,
    pub uniqueness_length: usize,
    pub plausibility_length: usize,
}

pub fn max_flow_remove_erroneous_edges(
    graph: &mut Graph,
    config: MaxFlowEcRemoverConfig,
    removal_handler: Option<Box<EdgeRemovalHandler<'_>>>,
) -> bool {
    use crate::common::modules::simplification::mf_ec_remover::MaxFlowEcRemover;

    if !config.enabled {
        return false;
    }
    let max_length = LengthThresholdFinder::max_erroneous_connection_length(
        graph.k() as usize,
        config.max_ec_length_coefficient,
    );
    MaxFlowEcRemover::new(
        max_length,
        config.uniqueness_length,
        config.plausibility_length,
        removal_handler,
    )
    .process(graph)
}
