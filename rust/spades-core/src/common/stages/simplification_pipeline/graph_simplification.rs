// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, iter::Peekable, str::FromStr};

use crate::common::{
    assembly_graph::{
        core::graph::EdgeId,
        graph_support::basic_edge_conditions::{
            CoverageUpperBound, EdgeCondition, LengthUpperBound,
        },
        index::edge_position_index::PositionGraph,
    },
    math::xmath,
    modules::simplification::{
        erroneous_connection_remover::{NotBulgeEcCondition, RelativeCoverageEcCondition},
        tip_clipper::{MismatchTipCondition, RelativeCoverageTipCondition},
    },
};

use super::simplification_settings::{LengthThresholdFinder, SimplifInfoContainer};

type Predicate = Box<dyn EdgeCondition + Sync>;

pub struct ParsedCondition {
    alternatives: Vec<Vec<Predicate>>,
}

impl EdgeCondition for ParsedCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.alternatives.iter().any(|requirements| {
            requirements
                .iter()
                .all(|requirement| requirement.check(graph, edge))
        })
    }
}

/// A series of brace-delimited conjunctions in the SPAdes INFO configuration.
pub struct ConditionParser<'a> {
    tokens: Peekable<std::vec::IntoIter<&'a str>>,
    k: usize,
    settings: SimplifInfoContainer,
    iter_run_progress: f64,
    max_length_bound: usize,
    max_coverage_bound: f64,
    requested_iterations: i32,
}

impl<'a> ConditionParser<'a> {
    pub fn new(
        k: usize,
        input: &'a str,
        settings: SimplifInfoContainer,
        iter_run_progress: f64,
    ) -> Self {
        let tokens: Vec<_> = input
            .split([' ', ',', ';'])
            .filter(|token| !token.is_empty())
            .collect();
        Self {
            tokens: tokens.into_iter().peekable(),
            k,
            settings,
            iter_run_progress,
            max_length_bound: 0,
            max_coverage_bound: 0.0,
            requested_iterations: 1,
        }
    }

    fn read_next(&mut self, parameter: &str) -> io::Result<&'a str> {
        self.tokens.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("missing simplification {parameter}"),
            )
        })
    }

    fn read_value<T: FromStr>(&mut self, parameter: &str) -> io::Result<T> {
        let token = self.read_next(parameter)?;
        token.parse().map_err(|_| invalid_value(parameter, token))
    }

    fn get_coverage_bound(&mut self) -> io::Result<f64> {
        let token = self.read_next("coverage bound")?;
        if token == "auto" {
            return Ok(self.settings.detected_coverage_bound());
        }
        token
            .parse()
            .map_err(|_| invalid_value("coverage bound", token))
    }

    fn parse_condition(
        &mut self,
        token: &str,
        min_length_bound: &mut usize,
        min_coverage_bound: &mut f64,
    ) -> io::Result<Predicate> {
        let length = match token {
            "tc_lb" => LengthThresholdFinder::max_tip_length(
                self.settings.read_length(),
                self.k,
                self.read_value("tip length coefficient")?,
            ),
            "rlmk" => {
                let read_length = self.settings.read_length();
                if read_length <= self.k {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "read length must exceed k",
                    ));
                }
                let coefficient = self.read_value::<f64>("read length minus k coefficient")?;
                xmath::round(coefficient * (read_length - self.k) as f64) as usize
            }
            "rl" => {
                let read_length = self.settings.read_length();
                if read_length == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "read length must be positive",
                    ));
                }
                let coefficient = self.read_value::<f64>("read length coefficient")?;
                xmath::round(coefficient * read_length as f64) as usize
            }
            "to_ec_lb" => LengthThresholdFinder::max_tip_originated_ec_length(
                self.settings.read_length(),
                self.k,
                self.read_value("tip-originated EC length coefficient")?,
            ),
            "ec_lb" => LengthThresholdFinder::max_erroneous_connection_length(
                self.k,
                self.read_value::<i64>("erroneous connection length coefficient")? as usize,
            ),
            "lb" => self.read_value::<i64>("length bound")? as usize,
            "cb" | "icb" => {
                let mut bound = self.get_coverage_bound()?;
                if token == "icb" {
                    bound *= self.iter_run_progress;
                }
                if bound < *min_coverage_bound {
                    *min_coverage_bound = bound;
                }
                return Ok(Box::new(CoverageUpperBound::new(bound)));
            }
            "nbr" => return Ok(Box::new(NotBulgeEcCondition)),
            "rcec_cb" => {
                return Ok(Box::new(RelativeCoverageEcCondition::new(
                    self.read_value("relative erroneous connection coverage ratio")?,
                )));
            }
            "rctc" => {
                return Ok(Box::new(RelativeCoverageTipCondition::new(
                    self.read_value("relative tip coverage ratio")?,
                )));
            }
            "disabled" => return Ok(Box::new(|_: &PositionGraph, _: EdgeId| false)),
            "mmm" => {
                return Ok(Box::new(MismatchTipCondition::new(
                    self.read_value("max mismatches")?,
                )));
            }
            _ => return Err(invalid_value("condition token", token)),
        };
        *min_length_bound = (*min_length_bound).min(length);
        Ok(Box::new(LengthUpperBound::new(length)))
    }

    fn parse_conjunction(
        &mut self,
        min_length: &mut usize,
        min_coverage: &mut f64,
    ) -> io::Result<Vec<Predicate>> {
        let mut conjunction = Vec::new();
        loop {
            let token = self.read_next("condition or closing brace")?;
            if token == "}" {
                return Ok(conjunction);
            }
            conjunction.push(self.parse_condition(token, min_length, min_coverage)?);
        }
    }

    pub fn parse(&mut self) -> io::Result<ParsedCondition> {
        if self.tokens.next_if_eq(&"loop").is_some() {
            self.requested_iterations = self.read_value("iteration count")?;
        }
        if self.tokens.peek() != Some(&"{") {
            return Err(invalid_value(
                "opening brace",
                self.tokens.peek().copied().unwrap_or(""),
            ));
        }

        let mut alternatives = Vec::new();
        while self.tokens.next_if_eq(&"{").is_some() {
            let mut min_length = usize::MAX;
            let mut min_coverage = f64::MAX;
            alternatives.push(self.parse_conjunction(&mut min_length, &mut min_coverage)?);
            self.max_length_bound = self.max_length_bound.max(min_length);
            if min_coverage > self.max_coverage_bound {
                self.max_coverage_bound = min_coverage;
            }
        }
        Ok(ParsedCondition { alternatives })
    }

    pub fn max_length_bound(&self) -> usize {
        self.max_length_bound
    }

    pub fn max_coverage_bound(&self) -> f64 {
        self.max_coverage_bound
    }

    pub fn requested_iterations(&self) -> i32 {
        self.requested_iterations
    }
}

fn invalid_value(parameter: &str, token: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("invalid simplification {parameter}: {token:?}"),
    )
}

use crate::common::assembly_graph::{
    core::graph::Graph,
    graph_support::{
        basic_edge_conditions::{
            AlternativesPresenceCondition, IsolatedEdgeCondition, SelfConjugateCondition,
        },
        comparators::CoverageComparator,
        detail_coverage::FlankingCoverage,
        edge_removal::{EdgeRemovalHandler, EdgeRemover},
        parallel_processing::{
            AlgoPtr, DisconnectionAlgorithm, LoopedAlgorithm, ParallelChunks,
            ParallelEdgeRemovingAlgorithm, ParallelInterestingElementFinder,
            PersistentAlgorithmBase, PersistentProcessingAlgorithm, ProcessingHooks,
        },
    },
};
use crate::common::modules::simplification::{
    erroneous_connection_remover::EcLoopRemover, tip_clipper::add_tip_condition,
};

pub type EdgeCallback<'a> = dyn FnMut(&PositionGraph, EdgeId) -> bool + 'a;

pub struct LowCoverageEdgeRemovingAlgorithm<'a> {
    base: PersistentProcessingAlgorithm<EdgeId, u64>,
    chunks: ParallelChunks,
    initial_condition: ParsedCondition,
    hooks: LowCoverageRemoval<'a>,
}

struct LowCoverageRemoval<'a> {
    condition: String,
    settings: SimplifInfoContainer,
    current_condition: Option<ParsedCondition>,
    proceed_condition: Option<CoverageUpperBound>,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    keep_condition: Option<Box<EdgeCallback<'a>>>,
}

impl ProcessingHooks<EdgeId> for LowCoverageRemoval<'_> {
    fn prepare_iteration(&mut self, graph: &PositionGraph, progress: f64) {
        let mut parser = ConditionParser::new(
            graph.master().k() as usize,
            &self.condition,
            self.settings,
            progress,
        );
        self.current_condition = Some(parser.parse().expect("validated EC removal condition"));
        self.proceed_condition = Some(CoverageUpperBound::new(parser.max_coverage_bound()));
    }

    fn proceed(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.proceed_condition
            .as_ref()
            .is_none_or(|bound| bound.check(graph, edge))
    }

    fn process(
        &mut self,
        graph: &mut Graph,
        edge: EdgeId,
        _: &mut dyn FnMut(&PositionGraph, EdgeId),
    ) -> bool {
        if self
            .keep_condition
            .as_mut()
            .is_some_and(|keep| keep(graph, edge))
        {
            return false;
        }
        let condition = self
            .current_condition
            .as_ref()
            .expect("prepared EC removal condition");
        if AlternativesPresenceCondition.check(graph, edge) && condition.check(graph, edge) {
            EdgeRemover::new(graph, self.removal_handler.as_deref_mut()).delete_edge(edge);
            return true;
        }
        false
    }
}

impl<'a> LowCoverageEdgeRemovingAlgorithm<'a> {
    pub fn new(
        graph: &mut Graph,
        condition: &str,
        settings: SimplifInfoContainer,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
        keep_condition: Option<Box<EdgeCallback<'a>>>,
        canonical_only: bool,
        track_changes: bool,
    ) -> io::Result<Self> {
        let initial_condition =
            ConditionParser::new(graph.k() as usize, condition, settings, 1.0).parse()?;
        Ok(Self {
            base: PersistentProcessingAlgorithm::new(
                graph,
                canonical_only,
                CoverageComparator::priority,
                track_changes,
            ),
            chunks: settings.parallel_chunks(),
            initial_condition,
            hooks: LowCoverageRemoval {
                condition: condition.to_owned(),
                settings,
                current_condition: None,
                proceed_condition: None,
                removal_handler,
                keep_condition,
            },
        })
    }
}

impl PersistentAlgorithmBase for LowCoverageEdgeRemovingAlgorithm<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let initial = &self.initial_condition;
        let finder = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, edge: EdgeId| {
                AlternativesPresenceCondition.check(graph, edge) && initial.check(graph, edge)
            },
            self.chunks,
        );
        self.base.run(
            graph,
            &finder,
            &mut self.hooks,
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub fn ec_remover_instance<'a>(
    graph: &mut Graph,
    condition: &str,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    keep_condition: Option<Box<EdgeCallback<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if condition.is_empty() {
        return Ok(None);
    }
    Ok(Some(Box::new(LowCoverageEdgeRemovingAlgorithm::new(
        graph,
        condition,
        settings,
        removal_handler,
        keep_condition,
        true,
        true,
    )?)))
}

pub fn self_conjugate_edge_remover_instance<'a>(
    graph: &mut Graph,
    condition: &str,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if condition.is_empty() {
        return Ok(None);
    }
    let parsed = ConditionParser::new(graph.k() as usize, condition, settings, 1.0).parse()?;
    let predicate = move |graph: &PositionGraph, edge| {
        SelfConjugateCondition.check(graph, edge) && parsed.check(graph, edge)
    };
    Ok(Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
        graph,
        predicate,
        settings.parallel_chunks(),
        removal_handler,
        true,
        |_, _| (),
        true,
        None,
    ))))
}

pub fn tip_clipper_with_condition<'a>(
    graph: &mut Graph,
    condition: impl EdgeCondition + Sync + 'a,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    track_changes: bool,
) -> AlgoPtr<'a> {
    Box::new(ParallelEdgeRemovingAlgorithm::new(
        graph,
        add_tip_condition(condition),
        settings.parallel_chunks(),
        removal_handler,
        true,
        PositionGraph::edge_length,
        track_changes,
        None,
    ))
}

pub fn tip_clipper_instance<'a>(
    graph: &mut Graph,
    condition: &str,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if condition.is_empty() {
        return Ok(None);
    }
    let mut parser = ConditionParser::new(graph.k() as usize, condition, settings, 1.0);
    let parsed = parser.parse()?;
    let count = parser.requested_iterations();
    if count == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "tip clipper iteration count is zero",
        ));
    }
    let algorithm = tip_clipper_with_condition(graph, parsed, settings, removal_handler, true);
    if count == 1 {
        return Ok(Some(algorithm));
    }
    Ok(Some(Box::new(LoopedAlgorithm::new(
        algorithm,
        1,
        count as usize,
        true,
    ))))
}

#[derive(Clone, Copy, Default)]
pub struct IsolatedEdgeRemoverConfig {
    pub enabled: bool,
    pub max_length: usize,
    pub use_rl_for_max_length: bool,
    pub max_coverage: f64,
    pub max_length_any_cov: usize,
    pub use_rl_for_max_length_any_cov: bool,
    pub rl_threshold_increase: usize,
}

pub fn isolated_edge_remover_instance<'a>(
    graph: &mut Graph,
    config: IsolatedEdgeRemoverConfig,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> Option<AlgoPtr<'a>> {
    if !config.enabled {
        return None;
    }
    let read_bound = settings
        .read_length()
        .wrapping_add(config.rl_threshold_increase);
    let max_length = if config.use_rl_for_max_length {
        read_bound.max(config.max_length)
    } else {
        config.max_length
    };
    let max_length_any_cov = if config.use_rl_for_max_length_any_cov {
        read_bound.max(config.max_length_any_cov)
    } else {
        config.max_length_any_cov
    };
    let length = LengthUpperBound::new(max_length);
    let unconditional_length = LengthUpperBound::new(max_length_any_cov);
    let coverage = CoverageUpperBound::new(config.max_coverage);
    let condition = move |graph: &PositionGraph, edge: EdgeId| {
        IsolatedEdgeCondition.check(graph, edge)
            && (unconditional_length.check(graph, edge)
                || (length.check(graph, edge) && coverage.check(graph, edge)))
    };
    Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
        graph,
        condition,
        settings.parallel_chunks(),
        removal_handler,
        true,
        |_, _| (),
        true,
        None,
    )))
}

pub fn low_flank_disconnector_instance<'a>(
    graph: &mut Graph,
    flanking_coverage: FlankingCoverage,
    coverage_bound: f64,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> Option<AlgoPtr<'a>> {
    if xmath::ls(coverage_bound, 0.0) {
        return None;
    }
    let condition = move |graph: &PositionGraph, edge| {
        graph.outgoing_edge_count(graph.edge_start(edge)) > 1
            && xmath::le(
                flanking_coverage.coverage_of_start(graph, edge),
                coverage_bound,
            )
    };
    Some(Box::new(DisconnectionAlgorithm::new(
        graph,
        condition,
        settings.parallel_chunks(),
        removal_handler,
        |_, _| (),
        true,
    )))
}

pub fn remove_hidden_loop_ec(
    graph: &mut Graph,
    flanking_coverage: FlankingCoverage,
    coverage_threshold: f64,
    relative_threshold: f64,
    removal_handler: Option<Box<EdgeRemovalHandler<'_>>>,
) -> bool {
    EcLoopRemover::new(
        flanking_coverage,
        coverage_threshold,
        relative_threshold,
        removal_handler,
    )
    .run(graph)
}

use crate::common::modules::simplification::{
    bulge_remover::{AlternativesAnalyzer, BulgeCallbackF, BulgeRemover, ParallelBulgeRemover},
    tip_clipper::add_dead_end_condition,
};

pub fn dead_end_instance<'a>(
    graph: &mut Graph,
    enabled: bool,
    condition: &str,
    settings: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if !enabled || condition.is_empty() {
        return Ok(None);
    }
    let parsed = ConditionParser::new(graph.k() as usize, condition, settings, 1.0).parse()?;
    Ok(Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
        graph,
        add_dead_end_condition(parsed),
        settings.parallel_chunks(),
        removal_handler,
        true,
        PositionGraph::edge_length,
        true,
        None,
    ))))
}

#[derive(Clone, Copy, Default)]
pub struct BulgeRemoverConfig {
    pub enabled: bool,
    pub main_iteration_only: bool,
    pub max_bulge_length_coefficient: f64,
    pub max_additive_length_coefficient: usize,
    pub max_coverage: f64,
    pub max_relative_coverage: f64,
    pub max_delta: usize,
    pub max_relative_delta: f64,
    pub max_number_edges: usize,
    pub dijkstra_vertex_limit: usize,
    pub parallel: bool,
    pub buff_size: usize,
    pub buff_cov_diff: f64,
    pub buff_cov_rel_diff: f64,
    pub min_identity: f64,
}

pub fn parse_br_config(graph: &Graph, config: BulgeRemoverConfig) -> AlternativesAnalyzer {
    let max_length = LengthThresholdFinder::max_bulge_length(
        graph.k() as usize,
        config.max_bulge_length_coefficient,
        config.max_additive_length_coefficient,
    );
    AlternativesAnalyzer::new(
        config.max_coverage,
        max_length,
        config.max_relative_coverage,
        config.max_delta,
        config.max_relative_delta,
        config.max_number_edges,
        config.dijkstra_vertex_limit,
        config.min_identity,
    )
}

pub fn br_instance<'a>(
    graph: &mut Graph,
    config: BulgeRemoverConfig,
    settings: SimplifInfoContainer,
    keep_condition: Option<Box<BulgeCallbackF<'a>>>,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> Option<AlgoPtr<'a>> {
    if !config.enabled || (config.main_iteration_only && !settings.main_iteration()) {
        return None;
    }
    let analyzer = parse_br_config(graph, config);
    if config.parallel {
        Some(Box::new(ParallelBulgeRemover::new(
            graph,
            settings.parallel_chunks(),
            config.buff_size,
            config.buff_cov_diff,
            config.buff_cov_rel_diff,
            analyzer,
            keep_condition,
            removal_handler,
            true,
        )))
    } else {
        Some(Box::new(BulgeRemover::new(
            graph,
            settings.parallel_chunks(),
            analyzer,
            keep_condition,
            removal_handler,
            true,
        )))
    }
}

use crate::common::assembly_graph::{
    core::graph_iterators::SmartEdgeSet,
    graph_support::{
        basic_edge_conditions::add_alternatives_presence_condition,
        edge_removal::ComponentRemovalHandler,
    },
};
use crate::common::modules::simplification::{
    complex_bulge_remover::ComplexBulgeRemover,
    complex_tip_clipper::ComplexTipClipper,
    erroneous_connection_remover::add_relative_coverage_ec_condition,
    relative_coverage_remover::{
        RelativeCovDisconnectionCondition, RelativeCoverageComponentRemover,
    },
    topological_edge_conditions::DefaultUniquenessPlausabilityCondition,
};

#[derive(Clone, Copy, Default)]
pub struct RelativeCoverageEcConfig {
    pub enabled: bool,
    pub max_ec_length: usize,
    pub rcec_ratio: f64,
}

pub fn relative_ec_remover_instance<'a>(
    graph: &mut Graph,
    config: RelativeCoverageEcConfig,
    info: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    keep_condition: Option<Box<EdgeCallback<'a>>>,
) -> Option<AlgoPtr<'a>> {
    if !config.enabled {
        return None;
    }
    let condition = add_relative_coverage_ec_condition(
        config.rcec_ratio,
        add_alternatives_presence_condition(LengthUpperBound::new(config.max_ec_length)),
    );
    Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
        graph,
        condition,
        info.parallel_chunks(),
        removal_handler,
        true,
        |_, _| (),
        true,
        keep_condition,
    )))
}

#[derive(Clone, Copy, Default)]
pub struct RelativeCoverageComponentConfig {
    pub enabled: bool,
    pub coverage_gap: f64,
    pub length_coeff: f64,
    pub tip_allowing_length_coeff: f64,
    pub vertex_count_limit: usize,
    pub max_ec_length_coefficient: usize,
    pub max_coverage_coeff: f64,
}

pub fn relative_coverage_component_remover_instance<'a>(
    graph: &mut Graph,
    flanking_coverage: FlankingCoverage,
    config: RelativeCoverageComponentConfig,
    info: SimplifInfoContainer,
    removal_handler: Option<Box<ComponentRemovalHandler<'a>>>,
) -> Option<AlgoPtr<'a>> {
    if !config.enabled {
        return None;
    }
    let path_bound = LengthThresholdFinder::max_erroneous_connection_length(
        graph.k() as usize,
        config.max_ec_length_coefficient,
    );
    let max_coverage = if xmath::ge(config.max_coverage_coeff, 0.0) {
        info.detected_coverage_bound() * config.max_coverage_coeff
    } else {
        f64::MAX
    };
    Some(Box::new(RelativeCoverageComponentRemover::new(
        graph,
        info.parallel_chunks(),
        flanking_coverage,
        config.coverage_gap,
        (info.read_length() as f64 * config.length_coeff) as usize,
        (info.read_length() as f64 * config.tip_allowing_length_coeff) as usize,
        path_bound,
        max_coverage,
        removal_handler,
        config.vertex_count_limit,
    )))
}

#[derive(Clone, Copy, Default)]
pub struct RelativeCoverageEdgeDisconnectorConfig {
    pub enabled: bool,
    pub diff_mult: f64,
    pub edge_sum: usize,
    pub unconditional_diff_mult: f64,
}

pub fn relatively_low_coverage_disconnector_instance<'a>(
    graph: &mut Graph,
    config: RelativeCoverageEdgeDisconnectorConfig,
    info: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> Option<AlgoPtr<'a>> {
    if !config.enabled {
        return None;
    }
    let relative = RelativeCovDisconnectionCondition::new(config.diff_mult, config.edge_sum);
    let absolute = RelativeCovDisconnectionCondition::new(config.unconditional_diff_mult, 0);
    let use_absolute = xmath::gr(config.unconditional_diff_mult, 0.0);
    let condition = move |graph: &PositionGraph, edge| {
        (use_absolute && absolute.check(graph, edge)) || relative.check(graph, edge)
    };
    Some(Box::new(DisconnectionAlgorithm::new(
        graph,
        condition,
        info.parallel_chunks(),
        removal_handler,
        |_, _| (),
        true,
    )))
}

#[derive(Clone, Copy, Default)]
pub struct ComplexBulgeRemoverConfig {
    pub enabled: bool,
    pub max_relative_length: f64,
    pub max_length_difference: usize,
}

pub fn complex_br_instance<'a>(
    graph: &mut Graph,
    config: ComplexBulgeRemoverConfig,
    restricted_edges: Option<&'a SmartEdgeSet>,
    info: SimplifInfoContainer,
) -> Option<AlgoPtr<'a>> {
    if !config.enabled {
        return None;
    }
    let length = (f64::from(graph.k()) * config.max_relative_length) as usize;
    Some(Box::new(ComplexBulgeRemover::new(
        graph,
        length,
        config.max_length_difference,
        restricted_edges,
        info.parallel_chunks(),
    )))
}

#[derive(Clone, Default)]
pub struct ComplexTipClipperConfig {
    pub enabled: bool,
    pub max_relative_coverage: f64,
    pub max_edge_len: usize,
    pub condition: String,
}

pub fn complex_tip_clipper_instance<'a>(
    graph: &mut Graph,
    config: &ComplexTipClipperConfig,
    info: SimplifInfoContainer,
    removal_handler: Option<Box<ComponentRemovalHandler<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if !config.enabled {
        return Ok(None);
    }
    let mut parser = ConditionParser::new(graph.k() as usize, &config.condition, info, 1.0);
    parser.parse()?;
    Ok(Some(Box::new(ComplexTipClipper::new(
        graph,
        config.max_relative_coverage,
        config.max_edge_len,
        parser.max_length_bound(),
        info.parallel_chunks(),
        removal_handler,
    ))))
}

#[derive(Clone, Copy, Default)]
pub struct TopologyTipClipperConfig {
    pub length_coeff: f64,
    pub uniqueness_length: usize,
    pub plausibility_length: usize,
}

pub fn topology_tip_clipper_instance<'a>(
    graph: &mut Graph,
    config: TopologyTipClipperConfig,
    info: SimplifInfoContainer,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
) -> AlgoPtr<'a> {
    let length = LengthUpperBound::new(LengthThresholdFinder::max_tip_length(
        info.read_length(),
        graph.k() as usize,
        config.length_coeff,
    ));
    let plausible = DefaultUniquenessPlausabilityCondition::new(
        config.uniqueness_length,
        config.plausibility_length,
    );
    tip_clipper_with_condition(
        graph,
        move |graph: &PositionGraph, edge| {
            length.check(graph, edge) && plausible.check(graph, edge)
        },
        info,
        removal_handler,
        false,
    )
}

#[derive(Clone, Copy, Default)]
pub struct LowCoveredEdgeRemoverConfig {
    pub enabled: bool,
    pub coverage_threshold: f64,
}

pub fn low_coverage_edge_remover_instance<'a>(
    graph: &mut Graph,
    config: LowCoveredEdgeRemoverConfig,
    info: SimplifInfoContainer,
    keep_condition: Option<Box<EdgeCallback<'a>>>,
) -> io::Result<Option<AlgoPtr<'a>>> {
    if !config.enabled {
        return Ok(None);
    }
    let read_length = info.read_length();
    let k = graph.k() as usize;
    if read_length <= k {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "read length must exceed k for low-coverage edge removal",
        ));
    }
    let threshold = config.coverage_threshold * (read_length - k) as f64 / read_length as f64;
    Ok(Some(Box::new(ParallelEdgeRemovingAlgorithm::new(
        graph,
        CoverageUpperBound::new(threshold),
        info.parallel_chunks(),
        None,
        true,
        CoverageComparator::priority,
        true,
        keep_condition,
    ))))
}
