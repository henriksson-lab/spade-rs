// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::bulge_remover::MostCoveredSimpleAlternativePathChooser;
use super::topological_edge_conditions::{MultiplicityCounter, unique_path_length_lower_bound};
use crate::common::assembly_graph::core::basic_graph_stats::cumulative_length;
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::graph_support::basic_edge_conditions::EdgeCondition;
use crate::common::assembly_graph::graph_support::detail_coverage::FlankingCoverage;
use crate::common::assembly_graph::graph_support::edge_removal::{
    EdgeDisconnector, EdgeRemovalHandler, EdgeRemover,
};
use crate::common::assembly_graph::graph_support::graph_processing_algorithm::EdgeProcessingAlgorithm;
use crate::common::assembly_graph::graph_support::parallel_processing::{
    ParallelChunks, ParallelInterestingElementFinder, PersistentAlgorithmBase,
    PersistentProcessingAlgorithm,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::path_finders::UniquePathFinder;
use crate::common::assembly_graph::paths::path_processor::{BestPathStorage, process_paths};
use crate::common::math::xmath;

pub struct RelativeCoverageEcCondition {
    rcec_ratio: f64,
}

impl RelativeCoverageEcCondition {
    pub fn new(rcec_ratio: f64) -> Self {
        Self { rcec_ratio }
    }

    fn sum_competitor_coverage(
        graph: &PositionGraph,
        ec_edge: EdgeId,
        edges: impl Iterator<Item = EdgeId>,
    ) -> f64 {
        edges
            .filter(|&edge| edge != ec_edge && graph.edge_start(edge) != graph.edge_end(edge))
            .map(|edge| CoverageIndex.coverage(graph, edge))
            .sum()
    }

    fn avg_locality_coverage(graph: &PositionGraph, edge: EdgeId) -> f64 {
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        let total_edges = graph.outgoing_edge_count(start) + graph.incoming_edge_count(end) - 2;
        (Self::sum_competitor_coverage(graph, edge, graph.outgoing_edges(start))
            + Self::sum_competitor_coverage(graph, edge, graph.incoming_edges(end)))
            / total_edges as f64
    }
}

impl EdgeCondition for RelativeCoverageEcCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let locality_coverage = Self::avg_locality_coverage(graph, edge) + 1.0;
        xmath::le(
            CoverageIndex.coverage(graph, edge),
            self.rcec_ratio * locality_coverage,
        )
    }
}

pub fn add_relative_coverage_ec_condition(
    rcec_ratio: f64,
    condition: impl EdgeCondition,
) -> impl Fn(&PositionGraph, EdgeId) -> bool {
    let relative_coverage = RelativeCoverageEcCondition::new(rcec_ratio);
    move |graph, edge| relative_coverage.check(graph, edge) && condition.check(graph, edge)
}

pub fn is_simple_bulge(graph: &PositionGraph, edge: EdgeId) -> bool {
    let start = graph.edge_start(edge);
    let end = graph.edge_end(edge);
    let count = graph.get_edges_between(start, end).len();
    count == graph.outgoing_edge_count(start)
        && count == graph.incoming_edge_count(end)
        && count >= 2
}

fn most_covered_alternative_path(graph: &PositionGraph, edge: EdgeId) -> Vec<EdgeId> {
    let mut chooser = MostCoveredSimpleAlternativePathChooser::new(graph, edge);
    let start = graph.edge_start(edge);
    let end = graph.edge_end(edge);
    process_paths(graph, 0, usize::MAX, start, end, &mut chooser, usize::MAX);
    let path = chooser.most_covered_path();
    if let Some((&first, &last)) = path.first().zip(path.last())
        && xmath::gr(chooser.max_coverage(), 0.0)
    {
        assert_eq!(graph.edge_start(first), start);
        assert_eq!(graph.edge_end(last), end);
        return path.to_vec();
    }
    Vec::new()
}

pub fn is_alternative_path_exist(graph: &PositionGraph, edge: EdgeId) -> bool {
    !most_covered_alternative_path(graph, edge).is_empty()
}

pub fn is_alternative_inclusive_path_exist(
    graph: &PositionGraph,
    forbidden_edge: EdgeId,
    compulsory_edge: EdgeId,
) -> bool {
    most_covered_alternative_path(graph, forbidden_edge).contains(&compulsory_edge)
}

pub fn is_reachable_bulge(graph: &PositionGraph, edge: EdgeId) -> bool {
    if is_alternative_path_exist(graph, edge) {
        return true;
    }
    graph
        .incoming_edges(graph.edge_end(edge))
        .chain(graph.outgoing_edges(graph.edge_start(edge)))
        .any(|incident| is_alternative_inclusive_path_exist(graph, incident, edge))
}

pub struct NotBulgeEcCondition;

impl EdgeCondition for NotBulgeEcCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        !is_reachable_bulge(graph, edge)
    }
}

pub fn add_not_bulge_ec_condition(
    condition: impl EdgeCondition,
) -> impl Fn(&PositionGraph, EdgeId) -> bool {
    move |graph, edge| NotBulgeEcCondition.check(graph, edge) && condition.check(graph, edge)
}

pub struct TopologicalThornCondition {
    max_jump_distance: usize,
    max_edge_count: usize,
}

impl TopologicalThornCondition {
    pub fn new(max_jump_distance: usize, max_edge_count: usize) -> Self {
        Self {
            max_jump_distance,
            max_edge_count,
        }
    }

    fn check_edge_counts(graph: &PositionGraph, edge: EdgeId) -> bool {
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        start != end
            && graph.outgoing_edge_count(start) == 2
            && graph.incoming_edge_count(start) == 1
            && graph.outgoing_edge_count(end) == 1
            && graph.incoming_edge_count(end) == 2
    }
}

impl EdgeCondition for TopologicalThornCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        if !Self::check_edge_counts(graph, edge) {
            return false;
        }
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        if graph.conjugate_vertex(start) == end {
            return true;
        }

        let mut callback = BestPathStorage::new(graph, |a, b| a.len() >= b.len());
        process_paths(
            graph,
            0,
            self.max_jump_distance,
            start,
            graph.conjugate_vertex(end),
            &mut callback,
            self.max_edge_count,
        );
        callback.best_path().is_some()
    }
}

pub struct AdditionalMdaThornCondition {
    uniqueness_length: usize,
}

impl AdditionalMdaThornCondition {
    pub fn new(uniqueness_length: usize) -> Self {
        Self { uniqueness_length }
    }

    fn check_uniqueness(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_length(edge) >= self.uniqueness_length
    }

    fn check_unique(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph.check_unique_incoming_edge(vertex)
            && self.check_uniqueness(graph, graph.get_unique_incoming_edge(vertex))
    }

    fn check_unique_condition(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.check_unique(graph, graph.edge_start(edge))
            || self.check_unique(graph, graph.conjugate_vertex(graph.edge_end(edge)))
    }

    fn check_alternatives_for_ec(graph: &PositionGraph, edges: Vec<EdgeId>, base: EdgeId) -> bool {
        edges.into_iter().all(|edge| {
            !(edge != base
                && graph.edge_length(edge) < 400
                && xmath::ls(
                    CoverageIndex.coverage(graph, edge) / CoverageIndex.coverage(graph, base),
                    15.0,
                ))
        })
    }

    fn check_for_ec_around(graph: &PositionGraph, edge: EdgeId) -> bool {
        Self::check_alternatives_for_ec(graph, graph.incident_edges(graph.edge_start(edge)), edge)
            && Self::check_alternatives_for_ec(
                graph,
                graph.incident_edges(graph.edge_end(edge)),
                edge,
            )
    }
}

impl EdgeCondition for AdditionalMdaThornCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.check_unique_condition(graph, edge) || Self::check_for_ec_around(graph, edge)
    }
}

#[derive(Default)]
struct LoopStats {
    coverage_removed: usize,
    dead_removed: usize,
    other_removed: usize,
}

pub struct EcLoopRemover<'a> {
    ec_threshold: f64,
    relative_threshold: f64,
    flanking_coverage: FlankingCoverage,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    loop_stats: LoopStats,
    rc_loop_stats: LoopStats,
}

impl<'a> EcLoopRemover<'a> {
    pub fn new(
        flanking_coverage: FlankingCoverage,
        ec_threshold: f64,
        relative_threshold: f64,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    ) -> Self {
        Self {
            ec_threshold,
            relative_threshold,
            flanking_coverage,
            removal_handler,
            loop_stats: LoopStats::default(),
            rc_loop_stats: LoopStats::default(),
        }
    }

    fn is_loop(graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_start(edge) == graph.edge_end(edge)
    }

    fn is_rc_loop(graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_start(edge) == graph.conjugate_vertex(graph.edge_end(edge))
    }

    fn is_any_loop(graph: &PositionGraph, edge: EdgeId) -> bool {
        Self::is_rc_loop(graph, edge) || Self::is_loop(graph, edge)
    }

    fn remove_hidden_loop_ec(&mut self, graph: &mut Graph, edge: EdgeId, break_on_end: bool) {
        if Self::is_loop(graph, edge) {
            self.loop_stats.coverage_removed += 1;
        } else {
            self.rc_loop_stats.coverage_removed += 1;
        }

        let k = graph.k() as usize;
        let length = graph.edge_length(edge);
        let edge_to_delete = if length <= k {
            edge
        } else if break_on_end {
            graph.split_edge(edge, length - k).1
        } else {
            graph.split_edge(edge, k).0
        };
        EdgeRemover::new(graph, self.removal_handler.as_deref_mut()).delete_edge(edge_to_delete);
    }

    fn remove_loop_with_no_check(&mut self, graph: &mut Graph, edge: EdgeId) {
        let start = graph.edge_start(edge);
        let (stats, dead) = if Self::is_loop(graph, edge) {
            (
                &mut self.loop_stats,
                graph.incoming_edge_count(start) == 1 || graph.outgoing_edge_count(start) == 1,
            )
        } else {
            (
                &mut self.rc_loop_stats,
                graph.incoming_edge_count(start) == 2,
            )
        };
        if dead {
            stats.dead_removed += 1;
        } else {
            stats.other_removed += 1;
        }
        EdgeRemover::new(graph, self.removal_handler.as_deref_mut()).delete_edge(edge);
    }

    fn find_hidden_loop_ec(&mut self, graph: &mut Graph, edge: EdgeId) -> bool {
        let incoming = self.flanking_coverage.get_in_cov(graph, edge);
        let outgoing = self.flanking_coverage.get_out_cov(graph, edge);
        if incoming * self.relative_threshold < outgoing && incoming < self.ec_threshold {
            self.remove_hidden_loop_ec(graph, edge, false);
            return true;
        }
        if outgoing * self.relative_threshold < incoming && outgoing < self.ec_threshold {
            self.remove_hidden_loop_ec(graph, edge, true);
            return true;
        }
        self.remove_loop_with_no_check(graph, edge);
        false
    }

    fn process_edge(&mut self, graph: &mut Graph, edge: EdgeId) -> bool {
        Self::is_any_loop(graph, edge) && self.find_hidden_loop_ec(graph, edge)
    }

    pub fn run(&mut self, graph: &mut Graph) -> bool {
        EdgeProcessingAlgorithm::new(false).run(
            graph,
            |_, _| (),
            |_: &PositionGraph, _| true,
            |graph, edge| self.process_edge(graph, edge),
        )
    }

    pub fn print_loop_stats(&self) -> String {
        format!(
            "Loops: accurately removed/deadend removed/other: {}/{}/{}\nRC loops: accurately removed/deadend removed/other: {}/{}/{}",
            self.loop_stats.coverage_removed,
            self.loop_stats.dead_removed,
            self.loop_stats.other_removed,
            self.rc_loop_stats.coverage_removed,
            self.rc_loop_stats.dead_removed,
            self.rc_loop_stats.other_removed,
        )
    }
}

fn disconnect_edges(
    graph: &mut Graph,
    vertex: VertexId,
    trim_len: usize,
    mut handler: Option<&mut EdgeRemovalHandler<'_>>,
) {
    while !graph.is_dead_end(vertex) {
        let edge = graph
            .outgoing_edges(vertex)
            .next()
            .expect("nonterminal vertex");
        EdgeDisconnector::new(graph, handler.as_deref_mut(), trim_len).disconnect(edge, false);
    }
}

fn outgoing_pair(graph: &PositionGraph, vertex: VertexId) -> [EdgeId; 2] {
    assert_eq!(graph.outgoing_edge_count(vertex), 2);
    let mut edges = graph.outgoing_edges(vertex);
    [edges.next().unwrap(), edges.next().unwrap()]
}

fn flanking_order(
    graph: &PositionGraph,
    vertex: VertexId,
    flanking_coverage: FlankingCoverage,
) -> [(EdgeId, f64); 2] {
    let mut edges = outgoing_pair(graph, vertex)
        .map(|edge| (edge, flanking_coverage.coverage_of_start(graph, edge)));
    if xmath::gr(edges[0].1, edges[1].1) {
        edges.swap(0, 1);
    }
    edges
}

pub struct MetaHiddenEcRemover<'a> {
    base: PersistentProcessingAlgorithm<VertexId>,
    chunks: ParallelChunks,
    flanking_coverage: FlankingCoverage,
    uniqueness_length: usize,
    relative_threshold: f64,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
}

impl<'a> MetaHiddenEcRemover<'a> {
    pub fn new(
        graph: &mut Graph,
        chunks: impl Into<ParallelChunks>,
        flanking_coverage: FlankingCoverage,
        uniqueness_length: usize,
        relative_threshold: f64,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    ) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(graph, false, |_, _| (), false),
            chunks,
            flanking_coverage,
            uniqueness_length,
            relative_threshold,
            removal_handler,
        }
    }

    fn check_uniqueness(graph: &PositionGraph, edge: EdgeId, uniqueness_length: usize) -> bool {
        unique_path_length_lower_bound(uniqueness_length).check(graph, edge)
    }

    fn check_suspicious(graph: &PositionGraph, vertex: VertexId, uniqueness_length: usize) -> bool {
        if graph.incoming_edge_count(vertex) != 1 || graph.outgoing_edge_count(vertex) != 2 {
            return false;
        }
        let [first, second] = outgoing_pair(graph, vertex);
        graph.conjugate_edge(first) == second
            && Self::check_uniqueness(
                graph,
                graph.get_unique_incoming_edge(vertex),
                uniqueness_length,
            )
    }

    fn process_hidden_ec(
        graph: &mut Graph,
        vertex: VertexId,
        flanking_coverage: FlankingCoverage,
        relative_threshold: f64,
        handler: Option<&mut EdgeRemovalHandler<'_>>,
    ) {
        let [(first, low), (_, high)] = flanking_order(graph, vertex, flanking_coverage);
        let trim_len = graph.k() as usize + 1;
        if xmath::ls(low * relative_threshold, high) {
            EdgeDisconnector::new(graph, handler, trim_len).disconnect(first, true);
        } else {
            disconnect_edges(graph, vertex, trim_len, handler);
        }
    }
}

impl PersistentAlgorithmBase for MetaHiddenEcRemover<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let uniqueness_length = self.uniqueness_length;
        let flanking_coverage = self.flanking_coverage;
        let relative_threshold = self.relative_threshold;
        let handler = &mut self.removal_handler;
        let check_suspicious = |graph: &PositionGraph, vertex| {
            Self::check_suspicious(graph, vertex, uniqueness_length)
        };
        let finder = ParallelInterestingElementFinder::new(check_suspicious, self.chunks);
        self.base.run(
            graph,
            &finder,
            &mut |graph: &mut Graph, vertex| {
                if !check_suspicious(graph, vertex) {
                    return false;
                }
                Self::process_hidden_ec(
                    graph,
                    vertex,
                    flanking_coverage,
                    relative_threshold,
                    handler.as_deref_mut(),
                );
                true
            },
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub struct HiddenEcRemover<'a> {
    base: PersistentProcessingAlgorithm<VertexId>,
    chunks: ParallelChunks,
    flanking_coverage: FlankingCoverage,
    uniqueness_length: usize,
    unreliability_threshold: f64,
    ec_threshold: f64,
    relative_threshold: f64,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
}

impl<'a> HiddenEcRemover<'a> {
    pub fn new(
        graph: &mut Graph,
        chunks: impl Into<ParallelChunks>,
        flanking_coverage: FlankingCoverage,
        uniqueness_length: usize,
        unreliability_coeff: f64,
        ec_threshold: f64,
        relative_threshold: f64,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    ) -> Self {
        let chunks = chunks.into();
        assert!(xmath::gr(unreliability_coeff, 0.0));
        Self {
            base: PersistentProcessingAlgorithm::new(graph, false, |_, _| (), false),
            chunks,
            flanking_coverage,
            uniqueness_length,
            unreliability_threshold: unreliability_coeff * ec_threshold,
            ec_threshold,
            relative_threshold,
            removal_handler,
        }
    }

    fn check_uniqueness(graph: &PositionGraph, edge: EdgeId, uniqueness_length: usize) -> bool {
        let multiplicity_counter = MultiplicityCounter::new(uniqueness_length, 8);
        let [first, second] = outgoing_pair(graph, graph.edge_end(edge));
        (graph.conjugate_edge(first) == second
            && multiplicity_counter.count(graph, edge, graph.edge_start(edge)) <= 1)
            || graph.edge_length(edge) >= uniqueness_length
    }

    fn check_suspicious(graph: &PositionGraph, vertex: VertexId, uniqueness_length: usize) -> bool {
        graph.incoming_edge_count(vertex) == 1
            && graph.outgoing_edge_count(vertex) == 2
            && Self::check_uniqueness(
                graph,
                graph.get_unique_incoming_edge(vertex),
                uniqueness_length,
            )
    }

    fn process_hidden_ec(
        graph: &mut Graph,
        vertex: VertexId,
        flanking_coverage: FlankingCoverage,
        unreliability_threshold: f64,
        ec_threshold: f64,
        relative_threshold: f64,
        handler: Option<&mut EdgeRemovalHandler<'_>>,
    ) -> bool {
        let [(first, low), (_, high)] = flanking_order(graph, vertex, flanking_coverage);
        let trim_len = graph.k() as usize + 1;
        if xmath::ls(high, unreliability_threshold) {
            disconnect_edges(graph, vertex, trim_len, handler);
            return true;
        }
        if xmath::ls(low * relative_threshold, high) && xmath::ls(low, ec_threshold) {
            EdgeDisconnector::new(graph, handler, trim_len).disconnect(first, true);
            return true;
        }
        false
    }
}

impl PersistentAlgorithmBase for HiddenEcRemover<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let uniqueness_length = self.uniqueness_length;
        let flanking_coverage = self.flanking_coverage;
        let unreliability_threshold = self.unreliability_threshold;
        let ec_threshold = self.ec_threshold;
        let relative_threshold = self.relative_threshold;
        let handler = &mut self.removal_handler;
        let check_suspicious = |graph: &PositionGraph, vertex| {
            Self::check_suspicious(graph, vertex, uniqueness_length)
        };
        let finder = ParallelInterestingElementFinder::new(check_suspicious, self.chunks);
        self.base.run(
            graph,
            &finder,
            &mut |graph: &mut Graph, vertex| {
                check_suspicious(graph, vertex)
                    && Self::process_hidden_ec(
                        graph,
                        vertex,
                        flanking_coverage,
                        unreliability_threshold,
                        ec_threshold,
                        relative_threshold,
                        handler.as_deref_mut(),
                    )
            },
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub struct SelfConjugateDisruptor<'a> {
    max_repeat_len: usize,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
}

impl<'a> SelfConjugateDisruptor<'a> {
    pub fn new(
        max_repeat_len: usize,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    ) -> Self {
        Self {
            max_repeat_len,
            removal_handler,
        }
    }

    fn process_edge(&mut self, graph: &mut Graph, edge: EdgeId) -> bool {
        if edge != graph.conjugate_edge(edge) {
            return false;
        }

        let edge_len = graph.edge_length(edge);
        let path = UniquePathFinder.unique_path_backward(graph, edge);
        let induced_repeat_len = cumulative_length(graph, &path).wrapping_sub(edge_len / 2);
        if induced_repeat_len > self.max_repeat_len || graph.is_dead_end(graph.edge_end(edge)) {
            let to_delete = if edge_len > 1 {
                graph.split_edge(edge, edge_len / 2).1
            } else {
                edge
            };
            EdgeRemover::new(graph, self.removal_handler.as_deref_mut()).delete_edge(to_delete);
            return true;
        }
        false
    }

    pub fn run(&mut self, graph: &mut Graph) -> bool {
        EdgeProcessingAlgorithm::new(true).run(
            graph,
            |_, _| (),
            |_: &PositionGraph, _| true,
            |graph, edge| self.process_edge(graph, edge),
        )
    }
}
