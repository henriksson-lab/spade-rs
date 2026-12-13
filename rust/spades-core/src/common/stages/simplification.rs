// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::io;

use crate::common::{
    assembly_graph::core::graph_iterators::SmartEdgeSet,
    assembly_graph::graph_support::parallel_processing::{
        CompositeAlgorithm, ParallelChunks, PersistentAlgorithmBase,
    },
    assembly_graph::stats::picture_dump::InfoPrinterPos,
    configs::{
        config_common::{InfoTree, load, load_child},
        launch_info::PipelineType,
    },
    math::xmath,
    modules::simplification::bulge_remover::BulgeCallbackF,
    pipeline::{
        graph_pack::GraphPack,
        graph_pack_helpers::detach_edge_index,
        stage::{AssemblyStage, SavesPolicy},
    },
    utils::perf::serial_time_trace::scope,
};

use super::{
    construction::ConstructionContext,
    simplification_pipeline::{
        graph_simplification::{
            EdgeCallback, IsolatedEdgeRemoverConfig, ec_remover_instance,
            isolated_edge_remover_instance, low_flank_disconnector_instance, remove_hidden_loop_ec,
            self_conjugate_edge_remover_instance, tip_clipper_instance,
        },
        rna_simplification::{
            low_complexity_short_edge_remover_instance, low_complexity_tip_clipper_instance,
        },
        simplification_settings::SimplifInfoContainer,
    },
};

fn restricted_edge_callback(edges: Option<&SmartEdgeSet>) -> Option<Box<EdgeCallback<'_>>> {
    edges.map(|edges| -> Box<EdgeCallback<'_>> {
        Box::new(move |_, edge| edges.lock().contains(&edge))
    })
}

fn restricted_bulge_callback(edges: Option<&SmartEdgeSet>) -> Option<Box<BulgeCallbackF<'_>>> {
    edges.map(|edges| -> Box<BulgeCallbackF<'_>> {
        Box::new(move |_, edge, _| edges.lock().contains(&edge))
    })
}

pub fn create_info_container(context: &impl ConstructionContext) -> SimplifInfoContainer {
    let launch = context.launch_info();
    let genomic_info = &context.graph_pack().genomic_info;
    let mut info = SimplifInfoContainer::new(launch.mode);
    info.set_read_length(launch.dataset.read_length)
        .set_main_iteration(launch.main_iteration)
        .set_parallel_chunks(ParallelChunks::new(
            5 * launch.max_threads,
            launch.max_threads,
        ))
        .set_detected_coverage_bound(genomic_info.ec_bound());
    if !launch.mode.uneven_depth() {
        info.set_detected_mean_coverage(genomic_info.estimated_mean());
    }
    info
}

#[derive(Clone, Default)]
struct InitialCleaningConfig {
    self_conj_condition: String,
    early_it_only: bool,
    activation_cov: f64,
    isolated: IsolatedEdgeRemoverConfig,
    tip_condition: String,
    ec_condition: String,
    disconnect_flank_cov: f64,
}

fn load_initial_cleaning(
    cfg: &mut InitialCleaningConfig,
    node: &InfoTree,
    complete: bool,
) -> io::Result<()> {
    load(
        &mut cfg.self_conj_condition,
        node,
        "self_conj_condition",
        complete,
    )?;
    load(&mut cfg.early_it_only, node, "early_it_only", complete)?;
    load(&mut cfg.activation_cov, node, "activation_cov", complete)?;
    load(&mut cfg.tip_condition, node, "tip_condition", complete)?;
    load(&mut cfg.ec_condition, node, "ec_condition", complete)?;
    load(
        &mut cfg.disconnect_flank_cov,
        node,
        "disconnect_flank_cov",
        complete,
    )?;
    load_child(
        &mut cfg.isolated,
        node,
        "ier",
        complete,
        |cfg, node, complete| {
            load(&mut cfg.enabled, node, "enabled", complete)?;
            load(
                &mut cfg.use_rl_for_max_length,
                node,
                "use_rl_for_max_length",
                complete,
            )?;
            load(
                &mut cfg.use_rl_for_max_length_any_cov,
                node,
                "use_rl_for_max_length_any_cov",
                complete,
            )?;
            load(&mut cfg.max_length, node, "max_length", complete)?;
            load(&mut cfg.max_coverage, node, "max_coverage", complete)?;
            load(
                &mut cfg.max_length_any_cov,
                node,
                "max_length_any_cov",
                complete,
            )?;
            load(
                &mut cfg.rl_threshold_increase,
                node,
                "rl_threshold_increase",
                complete,
            )
        },
    )
}

#[derive(Clone, Default)]
struct RawSimplificationConfig {
    init_clean: InitialCleaningConfig,
    hidden_ec_relative_threshold: f64,
}

fn load_raw_simplification(
    cfg: &mut RawSimplificationConfig,
    node: &InfoTree,
    complete: bool,
) -> io::Result<()> {
    load_child(
        &mut cfg.init_clean,
        node,
        "init_clean",
        complete,
        load_initial_cleaning,
    )?;
    load_child(
        &mut cfg.hidden_ec_relative_threshold,
        node,
        "her",
        complete,
        |threshold, child, complete| load(threshold, child, "relative_threshold", complete),
    )
}

fn load_simplification_config<T: Clone + Default>(
    base: &InfoTree,
    overlays: &[InfoTree],
    preliminary: bool,
    load: fn(&mut T, &InfoTree, bool) -> io::Result<()>,
) -> io::Result<T> {
    let mut config = T::default();
    let mut preliminary_config = None;
    for (index, tree) in std::iter::once(base).chain(overlays.iter()).enumerate() {
        load_child(&mut config, tree, "simp", index == 0, load)?;
        if let Some(node) = tree.child("preliminary_simp") {
            load(
                preliminary_config.get_or_insert_with(|| config.clone()),
                node,
                false,
            )?;
        }
    }
    if preliminary {
        preliminary_config.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "missing preliminary_simp configuration",
            )
        })
    } else {
        Ok(config)
    }
}

pub struct RawSimplification {
    config: RawSimplificationConfig,
}

impl RawSimplification {
    pub fn from_info(
        base: &InfoTree,
        overlays: &[InfoTree],
        preliminary: bool,
    ) -> io::Result<Self> {
        Ok(Self {
            config: load_simplification_config(
                base,
                overlays,
                preliminary,
                load_raw_simplification,
            )?,
        })
    }

    fn perform_init_cleaning(&self, info: SimplifInfoContainer) -> bool {
        let config = &self.config.init_clean;
        if config.early_it_only && info.main_iteration() {
            return false;
        }
        !(xmath::ge(config.activation_cov, 0.0)
            && xmath::ls(info.detected_mean_coverage(), config.activation_cov))
    }

    fn initial_cleaning_rna(&self, pack: &mut GraphPack, info: SimplifInfoContainer) {
        let graph = &mut pack.graph;
        let mut algorithms = CompositeAlgorithm::new(None);
        algorithms.add_algo(
            Some(Box::new(low_complexity_short_edge_remover_instance(
                graph,
                None,
                info.parallel_chunks(),
            ))),
            "poly A/T short edge remover",
        );
        algorithms.add_algo(
            Some(Box::new(low_complexity_tip_clipper_instance(
                graph,
                None,
                info.parallel_chunks(),
            ))),
            "poly A/T tip clipper",
        );
        algorithms.run(graph, true, 1.0);
        remove_hidden_loop_ec(
            graph,
            pack.flanking_coverage,
            info.detected_coverage_bound(),
            self.config.hidden_ec_relative_threshold,
            None,
        );
    }

    fn initial_cleaning(&self, pack: &mut GraphPack, info: SimplifInfoContainer) -> io::Result<()> {
        let graph = &mut pack.graph;
        let config = &self.config.init_clean;
        let mut algorithms = CompositeAlgorithm::new(None);
        algorithms.add_algo(
            self_conjugate_edge_remover_instance(graph, &config.self_conj_condition, info, None)?,
            "Self conjugate edge remover",
        );
        if self.perform_init_cleaning(info) {
            algorithms.add_algo(
                tip_clipper_instance(graph, &config.tip_condition, info, None)?,
                "Initial tip clipper",
            );
            algorithms.add_algo(
                ec_remover_instance(
                    graph,
                    &config.ec_condition,
                    info,
                    None,
                    restricted_edge_callback(pack.restricted_edges.as_ref()),
                )?,
                "Initial ec remover",
            );
            algorithms.add_algo(
                low_flank_disconnector_instance(
                    graph,
                    pack.flanking_coverage,
                    config.disconnect_flank_cov,
                    info,
                    None,
                ),
                "Disconnecting edges with low flanking coverage",
            );
            algorithms.add_algo(
                isolated_edge_remover_instance(graph, config.isolated, info, None),
                "Initial isolated edge remover",
            );
        }
        algorithms.run(graph, true, 1.0);
        Ok(())
    }
}

impl<C: ConstructionContext> AssemblyStage<C> for RawSimplification {
    fn name(&self) -> &str {
        "Raw Simplification"
    }
    fn id(&self) -> &str {
        "raw_simplification"
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        let info = create_info_container(context);
        let pack = context.graph_pack_mut();
        detach_edge_index(pack);
        pack.edge_index.clear();
        if matches!(info.mode(), PipelineType::Rna | PipelineType::Rnaviral) {
            let _trace = scope("Initial cleaing (RNA)", "");
            context.print_detail(InfoPrinterPos::BeforeRawSimplification)?;
            self.initial_cleaning_rna(context.graph_pack_mut(), info);
        }
        if info.mode() != PipelineType::Rna {
            let _trace = scope("Initial cleaing", "");
            context.print_detail(InfoPrinterPos::BeforeRawSimplification)?;
            self.initial_cleaning(context.graph_pack_mut(), info)?;
        }
        Ok(())
    }
}

use super::simplification_pipeline::graph_simplification::{
    BulgeRemoverConfig, br_instance, dead_end_instance,
};
use crate::common::{
    assembly_graph::graph_support::parallel_processing::{AlgorithmRunningHelper, LoopedAlgorithm},
    modules::simplification::compressor::compress_all_vertices,
};

fn load_bulge_remover(
    config: &mut BulgeRemoverConfig,
    node: &InfoTree,
    complete: bool,
) -> io::Result<()> {
    load(&mut config.enabled, node, "enabled", complete)?;
    load(
        &mut config.main_iteration_only,
        node,
        "main_iteration_only",
        complete,
    )?;
    load(
        &mut config.max_bulge_length_coefficient,
        node,
        "max_bulge_length_coefficient",
        complete,
    )?;
    load(
        &mut config.max_additive_length_coefficient,
        node,
        "max_additive_length_coefficient",
        complete,
    )?;
    load(&mut config.max_coverage, node, "max_coverage", complete)?;
    load(
        &mut config.max_relative_coverage,
        node,
        "max_relative_coverage",
        complete,
    )?;
    load(&mut config.max_delta, node, "max_delta", complete)?;
    load(
        &mut config.max_relative_delta,
        node,
        "max_relative_delta",
        complete,
    )?;
    load(
        &mut config.max_number_edges,
        node,
        "max_number_edges",
        complete,
    )?;
    load(
        &mut config.dijkstra_vertex_limit,
        node,
        "dijkstra_vertex_limit",
        complete,
    )?;
    load(&mut config.parallel, node, "parallel", complete)?;
    load(&mut config.buff_size, node, "buff_size", complete)?;
    load(&mut config.buff_cov_diff, node, "buff_cov_diff", complete)?;
    load(
        &mut config.buff_cov_rel_diff,
        node,
        "buff_cov_rel_diff",
        complete,
    )?;
    load(&mut config.min_identity, node, "min_identity", complete)
}

#[derive(Clone, Default)]
struct SimplificationConfig {
    cycle_iter_count: usize,
    tip_condition: String,
    ec_condition: String,
    dead_end_condition: String,
    dead_end_enabled: bool,
    bulge_remover: BulgeRemoverConfig,
}

fn load_simplification(
    config: &mut SimplificationConfig,
    node: &InfoTree,
    complete: bool,
) -> io::Result<()> {
    load(
        &mut config.cycle_iter_count,
        node,
        "cycle_iter_count",
        complete,
    )?;
    load_child(
        &mut config.tip_condition,
        node,
        "tc",
        complete,
        |condition, child, complete| load(condition, child, "condition", complete),
    )?;
    load_child(
        &mut config.ec_condition,
        node,
        "ec",
        complete,
        |condition, child, complete| load(condition, child, "condition", complete),
    )?;
    if let Some(dead_end) = node.child("dead_end") {
        load(&mut config.dead_end_enabled, dead_end, "enabled", complete)?;
        load(
            &mut config.dead_end_condition,
            dead_end,
            "condition",
            complete,
        )?;
    } else if complete {
        node.get::<bool>("dead_end.enabled")?;
    }
    load_child(
        &mut config.bulge_remover,
        node,
        "br",
        complete,
        load_bulge_remover,
    )
}

pub struct Simplification {
    config: SimplificationConfig,
    preliminary: bool,
}

impl Simplification {
    pub fn from_info(
        base: &InfoTree,
        overlays: &[InfoTree],
        preliminary: bool,
    ) -> io::Result<Self> {
        Ok(Self {
            config: load_simplification_config(base, overlays, preliminary, load_simplification)?,
            preliminary,
        })
    }

    fn simplify_graph(&self, pack: &mut GraphPack, info: SimplifInfoContainer) -> io::Result<()> {
        let graph = &mut pack.graph;
        let config = &self.config;
        let mut cycle = CompositeAlgorithm::new(None);
        let mut tips_and_bulges = CompositeAlgorithm::new(None);
        tips_and_bulges.add_algo(
            tip_clipper_instance(graph, &config.tip_condition, info, None)?,
            "Tip clipper",
        );
        tips_and_bulges.add_algo(
            dead_end_instance(
                graph,
                config.dead_end_enabled,
                &config.dead_end_condition,
                info,
                None,
            )?,
            "Dead end clipper",
        );
        tips_and_bulges.add_algo(
            br_instance(
                graph,
                config.bulge_remover,
                info,
                restricted_bulge_callback(pack.restricted_edges.as_ref()),
                None,
            ),
            "Bulge remover",
        );
        let rna_mode = info.mode() == PipelineType::Rna;
        if rna_mode {
            cycle.add_algo(
                Some(Box::new(LoopedAlgorithm::new(
                    Box::new(tips_and_bulges),
                    1,
                    usize::MAX,
                    false,
                ))),
                "",
            );
        } else {
            cycle.add_algo(Some(Box::new(tips_and_bulges)), "");
        }
        cycle.add_algo(
            ec_remover_instance(
                graph,
                &config.ec_condition,
                info,
                None,
                restricted_edge_callback(pack.restricted_edges.as_ref()),
            )?,
            "Low coverage edge remover",
        );
        AlgorithmRunningHelper::iterative_thresholds_run(
            graph,
            &mut cycle,
            config.cycle_iter_count,
            rna_mode,
            true,
        );
        AlgorithmRunningHelper::looped_run(graph, &mut cycle, 1, 10, false, true, 1.0);
        Ok(())
    }
}

impl<C: ConstructionContext> AssemblyStage<C> for Simplification {
    fn name(&self) -> &str {
        if self.preliminary {
            "Preliminary Simplification"
        } else {
            "Simplification"
        }
    }

    fn id(&self) -> &str {
        if self.preliminary {
            "simplification_preliminary"
        } else {
            "simplification"
        }
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        let info = create_info_container(context);
        let pack = context.graph_pack_mut();
        detach_edge_index(pack);
        pack.edge_index.clear();
        let pack = {
            let _trace = scope("Graph simplification", "");
            context.print_detail(InfoPrinterPos::BeforeSimplification)?;
            let pack = context.graph_pack_mut();
            self.simplify_graph(pack, info)?;
            pack
        };
        compress_all_vertices(&mut pack.graph, 1, true);
        Ok(())
    }
}

use super::simplification_pipeline::{
    graph_simplification::{
        ComplexBulgeRemoverConfig, ComplexTipClipperConfig, LowCoveredEdgeRemoverConfig,
        RelativeCoverageComponentConfig, RelativeCoverageEcConfig,
        RelativeCoverageEdgeDisconnectorConfig, TopologyTipClipperConfig, complex_br_instance,
        complex_tip_clipper_instance, low_coverage_edge_remover_instance,
        relative_coverage_component_remover_instance, relative_ec_remover_instance,
        relatively_low_coverage_disconnector_instance, topology_tip_clipper_instance,
    },
    simplification_settings::LengthThresholdFinder,
    single_cell_simplification::{
        HiddenEcRemoverConfig, InterstrandEcRemoverConfig, MaxFlowEcRemoverConfig,
        TopologyBasedEcRemoverConfig, TrBasedEcRemoverConfig, max_flow_remove_erroneous_edges,
        multiplicity_counting_remove_erroneous_edges, remove_hidden_ec, remove_thorns,
        topology_reliability_remove_erroneous_edges, topology_remove_erroneous_edges,
    },
};
use crate::common::{
    assembly_graph::{
        core::{
            basic_graph_stats::{AvgCoverageCounter, CumulativeLengthCounter, nx},
            graph::Graph,
            graph_core::EdgeId,
        },
        graph_support::{
            basic_edge_conditions::{CoverageUpperBound, EdgeCondition, LengthUpperBound},
            comparators::CoverageComparator,
            parallel_processing::{AdapterAlgorithm, ParallelEdgeRemovingAlgorithm},
        },
        index::edge_position_index::PositionGraph,
    },
    modules::simplification::{
        erroneous_connection_remover::{
            MetaHiddenEcRemover, SelfConjugateDisruptor, TopologicalThornCondition,
        },
        relative_coverage_remover::RelativeCoverageHelper,
        topological_edge_conditions::unique_incoming_path_length_lower_bound,
    },
};

#[derive(Clone, Default)]
struct CleanupConfig {
    topology_enabled: bool,
    topology_ec: TopologyBasedEcRemoverConfig,
    topology_reliability_ec: TrBasedEcRemoverConfig,
    interstrand_ec: InterstrandEcRemoverConfig,
    max_flow_ec: MaxFlowEcRemoverConfig,
    topology_tip: TopologyTipClipperConfig,
    relative_ec: RelativeCoverageEcConfig,
    relative_components: RelativeCoverageComponentConfig,
    relative_disconnector: RelativeCoverageEdgeDisconnectorConfig,
    complex_tip: ComplexTipClipperConfig,
    complex_bulge: ComplexBulgeRemoverConfig,
    tip: String,
    final_tip: String,
    bulge: BulgeRemoverConfig,
    final_bulge: BulgeRemoverConfig,
    subspecies_bulge: BulgeRemoverConfig,
    low_coverage: LowCoveredEdgeRemoverConfig,
    hidden_ec: HiddenEcRemoverConfig,
    isolated: IsolatedEdgeRemoverConfig,
}

macro_rules! load_section {
    ($config:expr, $tree:expr, $key:literal, $complete:expr, $( $field:ident => $name:literal ),+ $(,)?) => {
        load_child($config, $tree, $key, $complete, |config, node, complete| {
            $(load(&mut config.$field, node, $name, complete)?;)+
            Ok(())
        })
    };
}

fn load_cleanup(cfg: &mut CleanupConfig, node: &InfoTree, complete: bool) -> io::Result<()> {
    load(
        &mut cfg.topology_enabled,
        node,
        "topology_simplif_enabled",
        complete,
    )?;
    load_section!(&mut cfg.topology_ec, node, "tec", complete,
        max_ec_length_coefficient => "max_ec_length_coefficient",
        uniqueness_length => "uniqueness_length", plausibility_length => "plausibility_length")?;
    load_section!(&mut cfg.topology_reliability_ec, node, "trec", complete,
        max_ec_length_coefficient => "max_ec_length_coefficient",
        uniqueness_length => "uniqueness_length", unreliable_coverage => "unreliable_coverage")?;
    load_section!(&mut cfg.interstrand_ec, node, "isec", complete,
        max_ec_length_coefficient => "max_ec_length_coefficient",
        uniqueness_length => "uniqueness_length", span_distance => "span_distance")?;
    load_section!(&mut cfg.max_flow_ec, node, "mfec", complete,
        enabled => "enabled", max_ec_length_coefficient => "max_ec_length_coefficient",
        uniqueness_length => "uniqueness_length", plausibility_length => "plausibility_length")?;
    load_section!(&mut cfg.topology_tip, node, "ttc", complete,
        length_coeff => "length_coeff", uniqueness_length => "uniqueness_length",
        plausibility_length => "plausibility_length")?;
    load_section!(&mut cfg.relative_ec, node, "rcec", complete,
        enabled => "enabled", max_ec_length => "rcec_lb", rcec_ratio => "rcec_cb")?;
    load_section!(&mut cfg.relative_components, node, "rcc", complete,
        enabled => "enabled", coverage_gap => "coverage_gap", length_coeff => "max_length_coeff",
        tip_allowing_length_coeff => "max_length_with_tips_coeff", vertex_count_limit => "max_vertex_cnt",
        max_ec_length_coefficient => "max_ec_length_coefficient", max_coverage_coeff => "max_coverage_coeff")?;
    load_section!(&mut cfg.relative_disconnector, node, "red", complete,
        enabled => "enabled", diff_mult => "diff_mult", edge_sum => "edge_sum",
        unconditional_diff_mult => "unconditional_diff_mult")?;
    load_section!(&mut cfg.complex_tip, node, "complex_tc", complete,
        enabled => "enabled", max_relative_coverage => "max_relative_coverage",
        max_edge_len => "max_edge_len", condition => "condition")?;
    load_section!(&mut cfg.complex_bulge, node, "cbr", complete,
        enabled => "enabled", max_relative_length => "max_relative_length",
        max_length_difference => "max_length_difference")?;
    load_child(
        &mut cfg.tip,
        node,
        "tc",
        complete,
        |condition, node, complete| load(condition, node, "condition", complete),
    )?;
    load_child(
        &mut cfg.final_tip,
        node,
        "final_tc",
        complete,
        |condition, node, complete| load(condition, node, "condition", complete),
    )?;
    load_child(&mut cfg.bulge, node, "br", complete, load_bulge_remover)?;
    load_child(
        &mut cfg.final_bulge,
        node,
        "final_br",
        complete,
        load_bulge_remover,
    )?;
    load_child(
        &mut cfg.subspecies_bulge,
        node,
        "subspecies_br",
        complete,
        load_bulge_remover,
    )?;
    load_section!(&mut cfg.hidden_ec, node, "her", complete,
        enabled => "enabled", uniqueness_length => "uniqueness_length",
        unreliability_threshold => "unreliability_threshold", relative_threshold => "relative_threshold")?;
    load_section!(&mut cfg.isolated, node, "ier", complete,
        enabled => "enabled", max_length => "max_length", use_rl_for_max_length => "use_rl_for_max_length",
        max_coverage => "max_coverage", max_length_any_cov => "max_length_any_cov",
        use_rl_for_max_length_any_cov => "use_rl_for_max_length_any_cov", rl_threshold_increase => "rl_threshold_increase")
}

pub struct SimplificationCleanup {
    config: CleanupConfig,
    max_repeat_length: usize,
}

impl SimplificationCleanup {
    pub fn from_info(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut config = load_simplification_config(base, overlays, false, load_cleanup)?;
        let mut max_repeat_length = 0;
        for (index, tree) in std::iter::once(base).chain(overlays.iter()).enumerate() {
            let complete = index == 0;
            load(&mut max_repeat_length, tree, "max_repeat_length", complete)?;
            load_section!(&mut config.low_coverage, tree, "lcer", complete,
                enabled => "lcer_enabled", coverage_threshold => "lcer_coverage_threshold")?;
        }
        Ok(Self {
            config,
            max_repeat_length,
        })
    }

    fn final_remove_erroneous_edges(&self, graph: &mut Graph) -> usize {
        let config = &self.config;
        let mut changed = topology_remove_erroneous_edges(graph, config.topology_ec, None);
        changed |= topology_reliability_remove_erroneous_edges(
            graph,
            config.topology_reliability_ec,
            None,
        );
        changed |= remove_thorns(graph, config.interstrand_ec, None);
        changed |= multiplicity_counting_remove_erroneous_edges(graph, config.topology_ec, None);
        changed |= max_flow_remove_erroneous_edges(graph, config.max_flow_ec, None);
        usize::from(changed)
    }

    fn post_simplification(
        &self,
        pack: &mut GraphPack,
        info: SimplifInfoContainer,
    ) -> io::Result<()> {
        let graph = &mut pack.graph;
        let flanking = pack.flanking_coverage;
        let restricted = pack.restricted_edges.as_ref();
        let config = &self.config;
        let mut cycle = CompositeAlgorithm::new(None);
        if config.topology_enabled && info.main_iteration() {
            cycle.add_algo(
                Some(Box::new(AdapterAlgorithm::new(|graph: &mut Graph| {
                    self.final_remove_erroneous_edges(graph)
                }))),
                "Final removal of erroneous edges",
            );
            cycle.add_algo(
                Some(topology_tip_clipper_instance(
                    graph,
                    config.topology_tip,
                    info,
                    None,
                )),
                "Topology tip clipper",
            );
        }
        cycle.add_algo(
            relative_ec_remover_instance(
                graph,
                config.relative_ec,
                info,
                None,
                restricted_edge_callback(restricted),
            ),
            "Relative coverage erroneous connection remover",
        );
        cycle.add_algo(
            relative_coverage_component_remover_instance(
                graph,
                flanking,
                config.relative_components,
                info,
                None,
            ),
            "Relative coverage component remover",
        );
        cycle.add_algo(
            relatively_low_coverage_disconnector_instance(
                graph,
                config.relative_disconnector,
                info,
                None,
            ),
            "Disconnecting edges with relatively low coverage",
        );
        cycle.add_algo(
            complex_tip_clipper_instance(graph, &config.complex_tip, info, None)?,
            "Complex tip clipper",
        );
        cycle.add_algo(
            complex_br_instance(graph, config.complex_bulge, restricted, info),
            "Complex bulge remover",
        );
        cycle.add_algo(
            tip_clipper_instance(graph, &config.tip, info, None)?,
            "Tip clipper",
        );
        cycle.add_algo(
            tip_clipper_instance(graph, &config.final_tip, info, None)?,
            "Final tip clipper",
        );
        cycle.add_algo(
            br_instance(
                graph,
                config.bulge,
                info,
                restricted_bulge_callback(restricted),
                None,
            ),
            "Bulge remover",
        );
        cycle.add_algo(
            br_instance(
                graph,
                config.final_bulge,
                info,
                restricted_bulge_callback(restricted),
                None,
            ),
            "Final bulge remover",
        );
        cycle.add_algo(
            br_instance(
                graph,
                config.subspecies_bulge,
                info,
                restricted_bulge_callback(restricted),
                None,
            ),
            "Subspecies bulge remover",
        );

        if info.mode().is_metagenomic_pipeline() {
            let meta = config.interstrand_ec;
            let length =
                LengthUpperBound::new(LengthThresholdFinder::max_erroneous_connection_length(
                    graph.k() as usize,
                    meta.max_ec_length_coefficient,
                ));
            let coverage = RelativeCoverageHelper::new(flanking, 2.0);
            let uniqueness = unique_incoming_path_length_lower_bound(meta.uniqueness_length);
            let topology = TopologicalThornCondition::new(meta.span_distance, 5);
            let condition = move |graph: &PositionGraph, edge: EdgeId| {
                length.check(graph, edge)
                    && coverage.any_highly_covered_on_four_sides(graph, edge)
                    && uniqueness.check(graph, edge)
                    && topology.check(graph, edge)
            };
            cycle.add_algo(
                Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
                    graph,
                    condition,
                    info.parallel_chunks(),
                    None,
                    false,
                    |_, _| (),
                    true,
                    None,
                ))),
                "Thorn remover (meta)",
            );
        }
        if info.mode() == PipelineType::Rna {
            cycle.add_algo(
                Some(Box::new(low_complexity_tip_clipper_instance(
                    graph,
                    None,
                    info.parallel_chunks(),
                ))),
                "AT Tips",
            );
        }
        cycle.add_algo(
            low_coverage_edge_remover_instance(
                graph,
                config.low_coverage,
                info,
                restricted_edge_callback(restricted),
            )?,
            "Removing edges with low coverage",
        );
        AlgorithmRunningHelper::looped_run_primary_opening(graph, &mut cycle, 2, 10, 1.0);

        remove_hidden_ec(graph, flanking, config.hidden_ec, info, None);
        if info.mode().is_metagenomic_pipeline() {
            if !xmath::ls(config.hidden_ec.unreliability_threshold, 0.0) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "metagenomic hidden EC unreliability threshold must be negative",
                ));
            }
            let mut algorithm = MetaHiddenEcRemover::new(
                graph,
                info.parallel_chunks(),
                flanking,
                config.hidden_ec.uniqueness_length,
                config.hidden_ec.relative_threshold,
                None,
            );
            AlgorithmRunningHelper::looped_run(
                graph,
                &mut algorithm,
                1,
                usize::MAX,
                false,
                true,
                1.0,
            );
        }
        SelfConjugateDisruptor::new(self.max_repeat_length, None).run(graph);
        if let Some(mut isolated) =
            isolated_edge_remover_instance(graph, config.isolated, info, None)
        {
            let _scope = scope("Removing isolated edges", "");
            isolated.run(graph, false, 1.0);
        }
        let trusted_bound = pack.genomic_info.trusted_bound();
        if xmath::gr(trusted_bound, 0.0) {
            ParallelEdgeRemovingAlgorithm::new(
                graph,
                CoverageUpperBound::new(trusted_bound),
                info.parallel_chunks(),
                None,
                true,
                CoverageComparator::priority,
                true,
                None,
            )
            .run(graph, false, 1.0);
        }
        Ok(())
    }
}

impl<C: ConstructionContext> AssemblyStage<C> for SimplificationCleanup {
    fn name(&self) -> &str {
        "Simplification Cleanup"
    }
    fn id(&self) -> &str {
        "simplification_cleanup"
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        let info = create_info_container(context);
        {
            let _trace = scope("Post simplification", "");
            context.print_detail(InfoPrinterPos::BeforePostSimplification)?;
            self.post_simplification(context.graph_pack_mut(), info)?;
            context.print_detail(InfoPrinterPos::FinalSimplified)?;
        }
        let coverage = AvgCoverageCounter::new(&context.graph_pack().graph, 0).count();
        context.launch_info_mut().dataset.average_coverage = coverage;
        if context.launch_info().stage_diagnostics {
            let pack = context.graph_pack();
            let graph: &PositionGraph = &pack.graph;
            let length = CumulativeLengthCounter::new(graph, 0).count(true);
            eprintln!("After simplification:");
            eprintln!("  Average coverage = {coverage}");
            eprintln!("  Total length = {length}");
            eprintln!("  Median edge length: {}", nx(graph, 50.0));
            eprintln!("  Edges: {}", graph.e_size());
            eprintln!("  Vertices: {}", graph.size());
            if !context.launch_info().mode.uneven_depth()
                && xmath::ls(coverage, pack.genomic_info.ec_bound())
            {
                eprintln!(
                    "WARN: The determined erroneous connection coverage threshold may be determined improperly"
                );
            }
        }
        Ok(())
    }
}
