// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashSet;
use std::thread;

use super::bulge_utils::{get_sequence_by_path, rel_alignment_of_sequences};
use crate::common::assembly_graph::core::basic_graph_stats::{avg_coverage, cumulative_length};
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::core::graph_iterators::SmartSetIterator;
use crate::common::assembly_graph::graph_support::basic_edge_conditions::{
    CoverageUpperBound, EdgeCondition, LengthUpperBound, add_alternatives_presence_condition,
    has_alternatives,
};
use crate::common::assembly_graph::graph_support::comparators::CoverageComparator;
use crate::common::assembly_graph::graph_support::edge_removal::EdgeRemovalHandler;
use crate::common::assembly_graph::graph_support::parallel_processing::{
    InterestingElementFinder, ParallelInterestingElementFinder, PersistentAlgorithmBase,
    PersistentProcessingAlgorithm,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::path_processor::{PathCallback, PathProcessor};
use crate::common::math::xmath;
use crate::common::sequence::sequence_tools::EnsureEndsPositionAligner;

pub struct SimplePathCondition;

impl SimplePathCondition {
    pub fn check(&self, graph: &PositionGraph, edge: EdgeId, path: &[EdgeId]) -> bool {
        if edge == graph.conjugate_edge(edge)
            || path
                .iter()
                .any(|&step| edge == step || edge == graph.conjugate_edge(step))
        {
            return false;
        }
        for (i, &step) in path.iter().enumerate() {
            if step == graph.conjugate_edge(step)
                || path[i + 1..]
                    .iter()
                    .any(|&other| step == other || step == graph.conjugate_edge(other))
            {
                return false;
            }
        }
        true
    }
}

pub fn trivial_condition(_edge: EdgeId, path: &[EdgeId]) -> bool {
    for (i, &step) in path.iter().enumerate() {
        if path[i + 1..].contains(&step) {
            return false;
        }
    }
    true
}

pub struct MostCoveredSimpleAlternativePathChooser<'a> {
    graph: &'a PositionGraph,
    forbidden_edge: EdgeId,
    max_coverage: f64,
    most_covered_path: Vec<EdgeId>,
}

impl<'a> MostCoveredSimpleAlternativePathChooser<'a> {
    pub fn new(graph: &'a PositionGraph, edge: EdgeId) -> Self {
        Self {
            graph,
            forbidden_edge: edge,
            max_coverage: -1.0,
            most_covered_path: Vec::new(),
        }
    }

    pub fn max_coverage(&self) -> f64 {
        self.max_coverage
    }

    pub fn most_covered_path(&self) -> &[EdgeId] {
        &self.most_covered_path
    }
}

impl PathCallback for MostCoveredSimpleAlternativePathChooser<'_> {
    fn handle_reversed_path(&mut self, reversed_path: &[EdgeId]) {
        let path: Vec<_> = reversed_path.iter().rev().copied().collect();
        let coverage = avg_coverage(self.graph, &path);
        if path.contains(&self.forbidden_edge) {
            return;
        }
        if coverage > self.max_coverage
            && SimplePathCondition.check(self.graph, self.forbidden_edge, &path)
        {
            self.max_coverage = coverage;
            self.most_covered_path = path;
        }
    }
}

pub fn count_max_difference(absolute_diff: usize, length: usize, relative_diff: f64) -> usize {
    ((relative_diff * length as f64).floor() as usize).max(absolute_diff)
}

pub type BulgeCallbackF<'a> = dyn FnMut(&PositionGraph, EdgeId, &[EdgeId]) -> bool + 'a;

pub struct BulgeGluer<'a> {
    opt_callback: Option<Box<BulgeCallbackF<'a>>>,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
}

impl<'a> BulgeGluer<'a> {
    pub fn new(
        opt_callback: Option<Box<BulgeCallbackF<'a>>>,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    ) -> Self {
        Self {
            opt_callback,
            removal_handler,
        }
    }

    fn inner_process_bulge(graph: &mut Graph, edge: EdgeId, path: &[EdgeId]) {
        let aligner =
            EnsureEndsPositionAligner::new(cumulative_length(graph, path), graph.edge_length(edge));
        let mut prefix_length = 0_usize;
        let mut bulge_prefix_lengths = Vec::with_capacity(path.len());
        for &step in path {
            prefix_length = prefix_length.wrapping_add(graph.edge_length(step));
            bulge_prefix_lengths.push(aligner.get_position(prefix_length));
        }
        assert_eq!(bulge_prefix_lengths.last(), Some(&graph.edge_length(edge)));

        let mut edge_to_split = edge;
        let mut prev_length = 0;
        for (&step, position) in path.iter().zip(bulge_prefix_lengths) {
            if position > prev_length {
                let length = position - prev_length;
                if length != graph.edge_length(edge_to_split) {
                    let (first, second) = graph.split_edge(edge_to_split, length);
                    edge_to_split = second;
                    graph.glue_edges(first, step);
                } else {
                    graph.glue_edges(edge_to_split, step);
                }
            }
            prev_length = position;
        }
    }

    pub fn glue(&mut self, graph: &mut Graph, edge: EdgeId, path: &[EdgeId]) {
        if self
            .opt_callback
            .as_deref_mut()
            .is_some_and(|callback| callback(graph, edge, path))
        {
            return;
        }
        if let Some(handler) = &mut self.removal_handler {
            handler(graph, edge);
        }

        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        Self::inner_process_bulge(graph, edge, path);
        if !graph.related_vertices(start, end) {
            graph.compress_vertex(start);
        }
        graph.compress_vertex(end);
    }
}

#[derive(Clone, Copy)]
pub struct AlternativesAnalyzer {
    max_coverage: f64,
    max_length: usize,
    max_relative_coverage: f64,
    max_delta: usize,
    max_relative_delta: f64,
    max_edge_count: usize,
    dijkstra_vertex_limit: usize,
    min_identity: f64,
}

impl AlternativesAnalyzer {
    pub fn new(
        max_coverage: f64,
        max_length: usize,
        max_relative_coverage: f64,
        max_delta: usize,
        max_relative_delta: f64,
        max_edge_count: usize,
        dijkstra_vertex_limit: usize,
        min_identity: f64,
    ) -> Self {
        Self {
            max_coverage,
            max_length,
            max_relative_coverage,
            max_delta,
            max_relative_delta,
            max_edge_count,
            dijkstra_vertex_limit,
            min_identity,
        }
    }

    fn bulge_condition(
        &self,
        graph: &PositionGraph,
        edge: EdgeId,
        path: &[EdgeId],
        path_coverage: f64,
    ) -> bool {
        xmath::ge(
            path_coverage * self.max_relative_coverage,
            CoverageIndex.coverage(graph, edge),
        ) && SimplePathCondition.check(graph, edge, path)
    }

    fn identity_condition(&self, graph: &PositionGraph, edge: EdgeId, path: &[EdgeId]) -> bool {
        if xmath::eq(self.min_identity, 0.0) {
            return true;
        }
        let seq1 = graph.edge_data(edge).nucls();
        let seq2 = get_sequence_by_path(graph, graph.master().k() as usize, path);
        let identity = (1.0 - rel_alignment_of_sequences(seq1, &seq2)).max(0.0);
        xmath::ge(identity, self.min_identity)
    }

    pub fn analyze(&self, graph: &PositionGraph, edge: EdgeId) -> Vec<EdgeId> {
        let len = graph.edge_length(edge);
        if len > self.max_length
            || xmath::gr(CoverageIndex.coverage(graph, edge), self.max_coverage)
        {
            return Vec::new();
        }

        let delta = count_max_difference(self.max_delta, len, self.max_relative_delta);
        let mut chooser = MostCoveredSimpleAlternativePathChooser::new(graph, edge);
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        let max_path_len = len.wrapping_add(delta);
        let processor = PathProcessor::new(graph, start, max_path_len, self.dijkstra_vertex_limit);
        processor.process(
            end,
            len.saturating_sub(delta),
            max_path_len,
            &mut chooser,
            self.max_edge_count,
        );

        let path = chooser.most_covered_path();
        if let Some((&first, &last)) = path.first().zip(path.last()) {
            assert_eq!(graph.edge_start(first), start);
            assert_eq!(graph.edge_end(last), end);
        }

        let coverage = chooser.max_coverage();
        if xmath::gr(coverage, 0.0)
            && self.bulge_condition(graph, edge, path, coverage)
            && self.identity_condition(graph, edge, path)
        {
            chooser.most_covered_path
        } else {
            Vec::new()
        }
    }

    pub fn max_coverage(&self) -> f64 {
        self.max_coverage
    }

    pub fn max_length(&self) -> usize {
        self.max_length
    }
}

pub fn necessary_bulge_condition(
    max_length: usize,
    max_coverage: f64,
) -> impl Fn(&PositionGraph, EdgeId) -> bool + Sync {
    let length = LengthUpperBound::new(max_length);
    let coverage = CoverageUpperBound::new(max_coverage);
    add_alternatives_presence_condition(move |graph: &PositionGraph, edge| {
        length.check(graph, edge) && coverage.check(graph, edge)
    })
}

pub fn necessary_bulge_condition_for(
    analyzer: &AlternativesAnalyzer,
) -> impl Fn(&PositionGraph, EdgeId) -> bool + Sync + use<> {
    necessary_bulge_condition(analyzer.max_length(), analyzer.max_coverage())
}

pub fn bulge_candidate_finder(
    analyzer: &AlternativesAnalyzer,
    chunk_count: usize,
) -> impl InterestingElementFinder<EdgeId> + use<> {
    ParallelInterestingElementFinder::new(necessary_bulge_condition_for(analyzer), chunk_count)
}

pub struct BulgeRemover<'a> {
    base: PersistentProcessingAlgorithm<EdgeId, u64>,
    alternatives_analyzer: AlternativesAnalyzer,
    gluer: BulgeGluer<'a>,
    chunk_count: usize,
}

impl<'a> BulgeRemover<'a> {
    pub fn new(
        graph: &mut Graph,
        chunk_count: usize,
        alternatives_analyzer: AlternativesAnalyzer,
        opt_callback: Option<Box<BulgeCallbackF<'a>>>,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
        track_changes: bool,
    ) -> Self {
        assert!(chunk_count > 0);
        Self {
            base: PersistentProcessingAlgorithm::new(
                graph,
                true,
                CoverageComparator::priority,
                track_changes,
            ),
            alternatives_analyzer,
            gluer: BulgeGluer::new(opt_callback, removal_handler),
            chunk_count,
        }
    }

    fn process(
        analyzer: &AlternativesAnalyzer,
        gluer: &mut BulgeGluer<'_>,
        graph: &mut Graph,
        edge: EdgeId,
    ) -> bool {
        if !has_alternatives(graph, edge) {
            return false;
        }
        let alternative = analyzer.analyze(graph, edge);
        if alternative.is_empty() {
            return false;
        }
        gluer.glue(graph, edge, &alternative);
        true
    }
}

impl PersistentAlgorithmBase for BulgeRemover<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let analyzer = &self.alternatives_analyzer;
        let finder = bulge_candidate_finder(analyzer, self.chunk_count);
        let gluer = &mut self.gluer;
        self.base.run(
            graph,
            &finder,
            &mut |graph: &mut Graph, edge| Self::process(analyzer, gluer, graph, edge),
            force_primary_launch,
            iter_run_progress,
        )
    }
}

type SmartEdgeSet = SmartSetIterator<DeBruijnDataMaster, EdgeId, u64>;

struct BulgeInfo {
    id: usize,
    edge: EdgeId,
    alternative: Vec<EdgeId>,
}

pub struct ParallelBulgeRemover<'a> {
    buffer_size: usize,
    buffer_cov_diff: f64,
    buffer_cov_rel_diff: f64,
    alternatives_analyzer: AlternativesAnalyzer,
    gluer: BulgeGluer<'a>,
    chunk_count: usize,
    tracking: bool,
    iterator: SmartEdgeSet,
}

impl<'a> ParallelBulgeRemover<'a> {
    const SMALL_BUFFER_THRESHOLD: usize = 1000;

    pub fn new(
        graph: &mut Graph,
        chunk_count: usize,
        buffer_size: usize,
        buffer_cov_diff: f64,
        buffer_cov_rel_diff: f64,
        alternatives_analyzer: AlternativesAnalyzer,
        opt_callback: Option<Box<BulgeCallbackF<'a>>>,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
        track_changes: bool,
    ) -> Self {
        assert!(buffer_size > 0 && chunk_count > 0);
        let iterator = SmartSetIterator::with_priority(
            graph,
            true,
            true,
            CoverageComparator::priority,
            necessary_bulge_condition_for(&alternatives_analyzer),
        );
        iterator.detach(graph);
        Self {
            buffer_size,
            buffer_cov_diff,
            buffer_cov_rel_diff,
            alternatives_analyzer,
            gluer: BulgeGluer::new(opt_callback, removal_handler),
            chunk_count,
            tracking: track_changes,
            iterator,
        }
    }

    fn as_smart_set(graph: &mut Graph, edges: &[EdgeId]) -> SmartEdgeSet {
        SmartSetIterator::from_elements(
            graph,
            edges.iter().copied(),
            false,
            false,
            CoverageComparator::priority,
            |_, _| true,
        )
    }

    fn check_interacting(info: &BulgeInfo, involved_edges: &HashSet<EdgeId>) -> bool {
        involved_edges.contains(&info.edge)
            || info
                .alternative
                .iter()
                .any(|edge| involved_edges.contains(edge))
    }

    fn account_edge(graph: &PositionGraph, edge: EdgeId, involved_edges: &mut HashSet<EdgeId>) {
        involved_edges.insert(edge);
        involved_edges.insert(graph.conjugate_edge(edge));
    }

    fn account_edges(
        graph: &PositionGraph,
        info: &BulgeInfo,
        involved_edges: &mut HashSet<EdgeId>,
    ) {
        Self::account_edge(graph, info.edge, involved_edges);
        for &edge in &info.alternative {
            Self::account_edge(graph, edge, involved_edges);
        }
    }

    fn fill_edge_buffer(
        &self,
        graph: &PositionGraph,
        buffer: &mut Vec<EdgeId>,
        proceed_condition: impl EdgeCondition,
    ) -> bool {
        assert!(buffer.is_empty());
        let mut max_cov = f64::MIN_POSITIVE;
        let mut exhausted = false;
        while buffer.len() < self.buffer_size {
            let Some(edge) = self.iterator.current() else {
                break;
            };
            let cov = CoverageIndex.coverage(graph, edge);
            if buffer.is_empty() {
                max_cov = cov + self.buffer_cov_diff.max(self.buffer_cov_rel_diff * cov);
            }
            if !proceed_condition.check(graph, edge) {
                exhausted = true;
                break;
            }
            if xmath::gr(cov, max_cov) {
                break;
            }

            buffer.push(edge);
            self.iterator.advance();
        }

        exhausted |= self.iterator.is_end();
        self.iterator.release_current();
        !exhausted
    }

    fn find_bulges(&self, graph: &PositionGraph, edge_buffer: &[EdgeId]) -> Vec<Vec<BulgeInfo>> {
        let analyzer = self.alternatives_analyzer;
        let analyze_chunk = |start, edges: &[EdgeId]| {
            edges
                .iter()
                .enumerate()
                .filter_map(|(offset, &edge)| {
                    let alternative = analyzer.analyze(graph, edge);
                    (!alternative.is_empty()).then_some(BulgeInfo {
                        id: start + offset,
                        edge,
                        alternative,
                    })
                })
                .collect()
        };
        let workers = thread::available_parallelism()
            .map_or(1, usize::from)
            .min(self.chunk_count)
            .min(edge_buffer.len());
        if workers <= 1 {
            return vec![analyze_chunk(0, edge_buffer)];
        }

        let chunk_size = edge_buffer.len().div_ceil(workers);
        thread::scope(|scope| {
            let jobs: Vec<_> = edge_buffer
                .chunks(chunk_size)
                .enumerate()
                .map(|(i, edges)| scope.spawn(move || analyze_chunk(i * chunk_size, edges)))
                .collect();
            jobs.into_iter()
                .map(|job| job.join().expect("bulge search panicked"))
                .collect()
        })
    }

    fn merge_buffers(buffers: Vec<Vec<BulgeInfo>>) -> Vec<BulgeInfo> {
        let mut bulges: Vec<_> = buffers.into_iter().flatten().collect();
        bulges.sort_unstable_by_key(|info| info.id);
        bulges
    }

    fn retain_independent_bulges(graph: &mut Graph, bulges: &mut Vec<BulgeInfo>) -> SmartEdgeSet {
        let count = bulges.len();
        let mut independent = Vec::with_capacity(count);
        let mut involved_edges = HashSet::new();
        let interacting_edges = SmartSetIterator::with_priority(
            graph,
            false,
            false,
            CoverageComparator::priority,
            |_, _| true,
        );
        for info in bulges.drain(..) {
            if Self::check_interacting(&info, &involved_edges) {
                interacting_edges.push(graph, info.edge);
            } else {
                Self::account_edges(graph, &info, &mut involved_edges);
                independent.push(info);
            }
        }
        *bulges = independent;
        assert_eq!(bulges.len() + interacting_edges.size(), count);
        interacting_edges
    }

    fn basic_process_bulges(&mut self, graph: &mut Graph, edges: &SmartEdgeSet) -> usize {
        let mut triggered = 0;
        while let Some(edge) = edges.current() {
            let alternative = self.alternatives_analyzer.analyze(graph, edge);
            if !alternative.is_empty() {
                self.gluer.glue(graph, edge, &alternative);
                triggered += 1;
            }
            edges.advance();
        }
        triggered
    }

    fn process_bulges(
        &mut self,
        graph: &mut Graph,
        independent_bulges: &[BulgeInfo],
        interacting_edges: &SmartEdgeSet,
    ) -> usize {
        for info in independent_bulges {
            self.gluer.glue(graph, info.edge, &info.alternative);
        }
        independent_bulges.len() + self.basic_process_bulges(graph, interacting_edges)
    }
}

impl PersistentAlgorithmBase for ParallelBulgeRemover<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        _iter_run_progress: f64,
    ) -> usize {
        let mut primary_launch = force_primary_launch;
        if !self.iterator.is_attached(graph) {
            self.iterator.attach(graph);
            primary_launch = true;
        }

        if primary_launch {
            self.iterator.clear();
            let finder = bulge_candidate_finder(&self.alternatives_analyzer, self.chunk_count);
            finder.run(graph, &mut |edge| self.iterator.push(graph, edge));
        } else {
            assert!(self.tracking);
        }

        let mut triggered = 0;
        let mut proceed = true;
        while proceed {
            let mut buffer = Vec::with_capacity(self.buffer_size);
            proceed = self.fill_edge_buffer(graph, &mut buffer, |_: &PositionGraph, _| true);
            let count = if buffer.len() < Self::SMALL_BUFFER_THRESHOLD {
                let edges = Self::as_smart_set(graph, &buffer);
                let count = self.basic_process_bulges(graph, &edges);
                graph.remove_action_handler(edges.handler_id());
                count
            } else {
                let mut bulges = Self::merge_buffers(self.find_bulges(graph, &buffer));
                let interacting_edges = Self::retain_independent_bulges(graph, &mut bulges);
                let count = self.process_bulges(graph, &bulges, &interacting_edges);
                graph.remove_action_handler(interacting_edges.handler_id());
                count
            };

            proceed |= count > 0;
            triggered += count;
        }

        if !self.tracking {
            self.iterator.detach(graph);
        }
        triggered
    }
}
