// All Rights Reserved. See upstream LICENSE for details.

use std::cell::Cell;
use std::io;

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph},
    graph_support::{
        basic_edge_conditions::{CoverageUpperBound, EdgeCondition},
        comparators::CoverageComparator,
        edge_removal::{ComponentRemovalHandler, EdgeRemovalHandler},
        parallel_processing::{
            AlgoPtr, AlgorithmRunningHelper, CompositeAlgorithm, LoopedAlgorithm,
            ParallelEdgeRemovingAlgorithm,
        },
    },
    index::edge_position_index::PositionGraph,
};
use crate::common::pipeline::graph_pack::GraphPack;
use crate::common::stages::simplification_pipeline::{
    graph_simplification::{
        BulgeRemoverConfig, ConditionParser, RelativeCoverageComponentConfig,
        RelativeCoverageEdgeDisconnectorConfig, br_instance, ec_remover_instance,
        relative_coverage_component_remover_instance,
        relatively_low_coverage_disconnector_instance, tip_clipper_with_condition,
    },
    simplification_settings::SimplifInfoContainer,
};

fn tc_config() -> &'static str {
    "{ tc_lb 3.5, cb 1000000, rctc 2.0 }"
}

fn br_config(enabled: bool) -> BulgeRemoverConfig {
    BulgeRemoverConfig {
        enabled,
        main_iteration_only: false,
        max_bulge_length_coefficient: 4.0,
        max_additive_length_coefficient: 0,
        max_coverage: 1000.0,
        max_relative_coverage: 1.2,
        max_delta: 3,
        max_number_edges: usize::MAX,
        dijkstra_vertex_limit: usize::MAX,
        max_relative_delta: 0.1,
        parallel: true,
        buff_size: 10000,
        buff_cov_diff: 2.0,
        buff_cov_rel_diff: 0.2,
        min_identity: 0.0,
    }
}

fn ec_config() -> &'static str {
    "{ to_ec_lb 2, icb auto }"
}

fn rcc_config(enabled: bool) -> RelativeCoverageComponentConfig {
    RelativeCoverageComponentConfig {
        enabled,
        coverage_gap: 50.0,
        length_coeff: 3.0,
        tip_allowing_length_coeff: 5.0,
        vertex_count_limit: 100,
        max_ec_length_coefficient: 300,
        max_coverage_coeff: -1.0,
    }
}

fn red_config(enabled: bool) -> RelativeCoverageEdgeDisconnectorConfig {
    RelativeCoverageEdgeDisconnectorConfig {
        enabled,
        diff_mult: 75.0,
        edge_sum: 10000,
        unconditional_diff_mult: 100.0,
    }
}

fn conditioned_tip_clipper_instance<'a>(
    graph: &mut Graph,
    config: &str,
    info: SimplifInfoContainer,
    extra_condition: impl EdgeCondition + Sync + 'a,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if config.is_empty() {
        return Ok(None);
    }
    let mut parser = ConditionParser::new(graph.k() as usize, config, info, 1.0);
    let parsed = parser.parse()?;
    let iterations = parser.requested_iterations();
    if iterations <= 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "tip clipper iteration count must be positive",
        ));
    }
    let condition = move |graph: &PositionGraph, edge| {
        parsed.check(graph, edge) && extra_condition.check(graph, edge)
    };
    let algorithm = tip_clipper_with_condition(graph, condition, info, removal_handler, true);
    if iterations == 1 {
        return Ok(Some(algorithm));
    }
    Ok(Some(Box::new(LoopedAlgorithm::new(
        algorithm,
        1,
        iterations as usize,
        true,
    ))))
}

pub fn simplify(
    pack: &mut GraphPack,
    info: SimplifInfoContainer,
    relative_coverage_enabled: bool,
    removal_handler: Option<&dyn Fn(EdgeId)>,
) -> io::Result<()> {
    let edge_quality_handler = pack.edge_quality_handler();
    let flanking_handler = pack.flanking_coverage_handler();
    let using_edge_quality = pack.is_attached(edge_quality_handler);
    let edge_quality = &pack.edge_quality;
    let flanking_coverage = pack.flanking_coverage;
    let graph = &mut pack.graph;
    let iteration = Cell::new(0);
    let mut algorithm = CompositeAlgorithm::new(Some(Box::new(|_| {
        iteration.set(iteration.get() + 1);
        eprintln!("Simplification cycle, iteration {}", iteration.get());
    })));
    let edge_handler = || -> Option<Box<EdgeRemovalHandler<'_>>> {
        removal_handler.map(|handler| {
            Box::new(move |_: &PositionGraph, edge| handler(edge)) as Box<EdgeRemovalHandler<'_>>
        })
    };
    let component_handler: Option<Box<ComponentRemovalHandler<'_>>> =
        removal_handler.map(|handler| {
            Box::new(
                move |_: &PositionGraph, edges: &std::collections::BTreeSet<EdgeId>| {
                    for &edge in edges {
                        handler(edge);
                    }
                },
            ) as Box<ComponentRemovalHandler<'_>>
        });

    algorithm.add_algo(
        conditioned_tip_clipper_instance(
            graph,
            tc_config(),
            info,
            move |graph: &PositionGraph, edge| {
                !using_edge_quality || edge_quality.is_zero_quality(graph, edge)
            },
            edge_handler(),
        )?,
        "Tip clipper",
    );
    algorithm.add_algo(
        br_instance(graph, br_config(false), info, None, edge_handler()),
        "Bulge remover",
    );
    algorithm.add_algo(
        ec_remover_instance(graph, ec_config(), info, edge_handler(), None)?,
        "Low coverage edge remover with bounded length",
    );
    AlgorithmRunningHelper::iterative_thresholds_run(graph, &mut algorithm, 3, false, true);

    iteration.set(0);
    let low_coverage_threshold = (info.detected_mean_coverage() / 100.0).max(2.0);
    eprintln!("Unconditional coverage lower bound set at {low_coverage_threshold}");
    algorithm.add_algo(
        Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
            graph,
            CoverageUpperBound::new(low_coverage_threshold),
            info.parallel_chunks(),
            edge_handler(),
            true,
            CoverageComparator::priority,
            true,
            None,
        ))),
        "Removing all edges below the unconditional coverage bound",
    );
    algorithm.add_algo(
        relative_coverage_component_remover_instance(
            graph,
            flanking_coverage,
            rcc_config(relative_coverage_enabled),
            info,
            component_handler,
        ),
        "Removing subgraphs based on relative coverage",
    );
    algorithm.add_algo(
        relatively_low_coverage_disconnector_instance(
            graph,
            red_config(relative_coverage_enabled),
            info,
            edge_handler(),
        ),
        "Disconnecting relatively low covered edges",
    );
    AlgorithmRunningHelper::looped_run(graph, &mut algorithm, 1, 10, false, true, 1.0);
    drop(algorithm);
    debug_assert!(!using_edge_quality || pack.is_attached(edge_quality_handler));
    debug_assert!(pack.is_attached(flanking_handler));
    Ok(())
}
