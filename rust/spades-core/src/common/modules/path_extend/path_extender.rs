// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2014-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::BTreeSet, sync::Arc};

use crate::common::{
    assembly_graph::{
        core::{coverage::CoverageIndex, graph::EdgeId},
        graph_support::detail_coverage::FlankingCoverage,
        paths::{
            bidirectional_path::{BidirectionalPath, Gap, PathGraph, Trash},
            bidirectional_path_container::PathContainer,
        },
    },
    math::xmath,
};

use super::{
    pe_utils::{GraphCoverageMap, LoopDetector, get_loop_and_exit},
    scaff_supplementary::UsedUniqueStorage,
    weight_counter::WeightCounter,
};

pub fn create_path(
    graph: &PathGraph,
    paths: &mut PathContainer,
    coverage_map: &Arc<GraphCoverageMap>,
    path: &BidirectionalPath,
) -> BidirectionalPath {
    add_path(graph, paths, coverage_map, path.clone())
}

pub fn add_path(
    graph: &PathGraph,
    paths: &mut PathContainer,
    coverage_map: &Arc<GraphCoverageMap>,
    path: BidirectionalPath,
) -> BidirectionalPath {
    let pair = paths.add(graph, path);
    coverage_map.subscribe_pair(pair);
    pair.0
        .downgrade()
        .upgrade()
        .expect("inserted path is owned by the container")
}

pub trait ShortLoopEstimator {
    fn estimate_simple_cycle_count(
        &self,
        path: &BidirectionalPath,
        backward_edge: EdgeId,
        exit_edge: EdgeId,
    ) -> usize;
}

pub struct ShortLoopResolver<'a, E> {
    graph: &'a PathGraph,
    estimator: E,
    plasmid: bool,
}

impl<'a, E: ShortLoopEstimator> ShortLoopResolver<'a, E> {
    const BASIC_N_CNT: usize = 100;

    pub fn new(graph: &'a PathGraph, estimator: E, plasmid: bool) -> Self {
        Self {
            graph,
            estimator,
            plasmid,
        }
    }

    pub fn resolve_short_loop(&self, path: &BidirectionalPath) {
        if path.is_empty() {
            return;
        }
        if let Some(short_loop) = get_loop_and_exit(self.graph, path.back()) {
            self.make_best_choice(
                path,
                short_loop.back_cycle_edge,
                short_loop.loop_outgoing,
                short_loop.loop_incoming,
            );
        }
    }

    fn undo_cycles(
        &self,
        path: &BidirectionalPath,
        back_cycle_edge: EdgeId,
        loop_incoming: EdgeId,
    ) {
        if path.size() <= 2 {
            return;
        }
        let forward = path.back();
        let size = path.size();
        let mut loop_start = size;
        while loop_start > 2
            && path.at(loop_start - 1) == forward
            && path.at(loop_start - 2) == back_cycle_edge
        {
            loop_start -= 2;
        }
        if path.at(loop_start - 1) == forward {
            path.pop_back_count(self.graph, size - loop_start);
        } else if loop_start != size {
            let gap = path.gap_at(loop_start);
            path.pop_back_count(self.graph, size - loop_start);
            if path.back() != loop_incoming {
                let restored_gap = (gap.gap
                    - self.graph.edge_length(loop_incoming) as i32
                    - self.graph.edge_length(forward) as i32)
                    .max(0);
                path.push_back(
                    self.graph,
                    loop_incoming,
                    Gap::with_details(
                        restored_gap,
                        Trash {
                            previous: gap.trash.previous,
                            current: 0,
                        },
                        true,
                        None,
                    ),
                );
            }
            path.push_back(self.graph, forward, Gap::default());
        }
    }

    fn make_best_choice(
        &self,
        path: &BidirectionalPath,
        back: EdgeId,
        exit: EdgeId,
        incoming: EdgeId,
    ) {
        let graph = self.graph;
        let forward = path.back();
        self.undo_cycles(path, back, incoming);
        let count = self.estimator.estimate_simple_cycle_count(path, back, exit);
        if count == 0 {
            path.push_back(graph, exit, Gap::default());
            return;
        }
        path.push_back(graph, back, Gap::default());
        if count == 1
            || (self.plasmid
                && count.saturating_mul(graph.edge_length(forward) + graph.edge_length(exit))
                    < 1000)
        {
            for _ in 1..count {
                path.push_back(graph, forward, Gap::default());
                path.push_back(graph, back, Gap::default());
            }
            path.push_back(graph, forward, Gap::default());
            path.push_back(graph, exit, Gap::default());
        } else {
            let k = graph.master().k() as usize;
            let overlap = k.saturating_sub(graph.edge_length(forward));
            path.push_back(
                graph,
                exit,
                Gap::with_details(
                    (k + Self::BASIC_N_CNT - overlap) as i32,
                    Trash {
                        previous: 0,
                        current: overlap as u32,
                    },
                    true,
                    None,
                ),
            );
        }
    }
}

pub struct CoverageLoopEstimator<'a> {
    graph: &'a PathGraph,
    flanking_coverage: FlankingCoverage,
}

impl<'a> CoverageLoopEstimator<'a> {
    pub fn new(graph: &'a PathGraph, flanking_coverage: FlankingCoverage) -> Self {
        Self {
            graph,
            flanking_coverage,
        }
    }
}

impl ShortLoopEstimator for CoverageLoopEstimator<'_> {
    fn estimate_simple_cycle_count(
        &self,
        path: &BidirectionalPath,
        backward_edge: EdgeId,
        exit_edge: EdgeId,
    ) -> usize {
        assert!(path.size() > 1);
        let forward = path.back();
        let incoming = path.at(path.size() - 2);
        let average = (self.flanking_coverage.get_out_cov(self.graph, incoming)
            + self.flanking_coverage.get_in_cov(self.graph, exit_edge))
            / 2.0;
        let forward_count = xmath::round(CoverageIndex.coverage(self.graph, forward) / average);
        let back_count = xmath::round(CoverageIndex.coverage(self.graph, backward_edge) / average);
        xmath::round((forward_count - 1.0).min(back_count).max(0.0)) as usize
    }
}

pub struct PairedInfoLoopEstimator<'a> {
    graph: &'a PathGraph,
    weights: &'a dyn WeightCounter,
    weight_threshold: f64,
}

impl<'a> PairedInfoLoopEstimator<'a> {
    pub fn new(
        graph: &'a PathGraph,
        weights: &'a dyn WeightCounter,
        weight_threshold: f64,
    ) -> Self {
        Self {
            graph,
            weights,
            weight_threshold,
        }
    }

    fn no_self_paired_info(&self, backward: EdgeId, forward: EdgeId) -> bool {
        let max_insert_size = self.weights.paired_library().get_is_max();
        let forward_length = self.graph.edge_length(forward) as i32;
        let cycle = BidirectionalPath::from_edge(self.graph, backward);
        let excluded = BTreeSet::new();
        while cycle.length() < max_insert_size + self.graph.edge_length(backward) {
            if xmath::gr(
                self.weights
                    .count_weight(&cycle, backward, &excluded, forward_length),
                self.weight_threshold,
            ) {
                return false;
            }
            cycle.push_back(self.graph, backward, Gap::new(forward_length));
        }
        true
    }
}

impl ShortLoopEstimator for PairedInfoLoopEstimator<'_> {
    fn estimate_simple_cycle_count(
        &self,
        path: &BidirectionalPath,
        backward_edge: EdgeId,
        _: EdgeId,
    ) -> usize {
        assert!(path.size() > 1);
        let weight = self
            .weights
            .count_weight(path, backward_edge, &BTreeSet::new(), 0);
        if !xmath::gr(weight, self.weight_threshold) {
            0
        } else if self.no_self_paired_info(backward_edge, path.back()) {
            1
        } else {
            2
        }
    }
}

pub struct CombinedLoopEstimator<'a> {
    paired: PairedInfoLoopEstimator<'a>,
    coverage: CoverageLoopEstimator<'a>,
}

impl<'a> CombinedLoopEstimator<'a> {
    pub fn new(
        graph: &'a PathGraph,
        flanking: FlankingCoverage,
        weights: &'a dyn WeightCounter,
        weight_threshold: f64,
    ) -> Self {
        Self {
            paired: PairedInfoLoopEstimator::new(graph, weights, weight_threshold),
            coverage: CoverageLoopEstimator::new(graph, flanking),
        }
    }
}

impl ShortLoopEstimator for CombinedLoopEstimator<'_> {
    fn estimate_simple_cycle_count(
        &self,
        path: &BidirectionalPath,
        backward_edge: EdgeId,
        exit_edge: EdgeId,
    ) -> usize {
        let count = self
            .paired
            .estimate_simple_cycle_count(path, backward_edge, exit_edge);
        if count == 1
            && self
                .coverage
                .estimate_simple_cycle_count(path, backward_edge, exit_edge)
                > 1
        {
            2
        } else {
            count
        }
    }
}

pub struct InsertSizeLoopDetector<'a> {
    graph: &'a PathGraph,
    visited_cycles: Arc<GraphCoverageMap>,
    paths: PathContainer,
    min_cycle_len: usize,
}

impl<'a> InsertSizeLoopDetector<'a> {
    pub fn new(graph: &'a PathGraph, min_cycle_len: usize) -> Self {
        Self {
            graph,
            visited_cycles: GraphCoverageMap::new(),
            paths: PathContainer::new(),
            min_cycle_len,
        }
    }

    pub fn check_cycled_non_is(&self, path: &BidirectionalPath) -> bool {
        if path.size() <= 2 {
            return false;
        }
        let start = path.size() - 2;
        let last = path.sub_path_from(self.graph, start);
        let first = path.find_first_path(&last, 0);
        assert!(first >= 0);
        first as usize != start
    }

    pub fn check_cycled(&self, path: &BidirectionalPath) -> bool {
        self.find_cycle_start(path).is_some()
    }

    pub fn find_pos_is(&self, path: &BidirectionalPath) -> Option<usize> {
        (0..path.size())
            .rev()
            .find(|&index| path.length_at(index) >= self.min_cycle_len)
    }

    pub fn find_cycle_start(&self, path: &BidirectionalPath) -> Option<usize> {
        let index = self.find_pos_is(path)?;
        let last = path.sub_path_from(self.graph, index);
        let pos = usize::try_from(path.find_first_path(&last, 0)).ok()?;
        (pos != index).then_some(pos)
    }

    pub fn remove_cycle(&self, path: &BidirectionalPath) -> Option<usize> {
        let pos = self.find_cycle_start(path)?;
        let last = self.find_pos_is(path).expect("cycle tail");
        assert!(last > pos);
        path.pop_back_count(self.graph, path.size() - last);
        Some(pos)
    }

    pub fn in_existing_loop(&self, path: &BidirectionalPath) -> bool {
        if path.is_empty() {
            return false;
        }
        for (cycle, _) in self.visited_cycles.get_edge_paths(path.back()) {
            let Some(cycle) = cycle.upgrade() else {
                continue;
            };
            if cycle.is_empty() {
                continue;
            }
            let Ok(pos) = usize::try_from(path.find_last_path(&cycle)) else {
                continue;
            };
            let start = pos + cycle.size();
            let mut last = start;
            let mut repeated = true;
            for index in (start..path.size().saturating_sub(cycle.size())).step_by(cycle.size()) {
                if !path.compare_from(index, &cycle) {
                    repeated = false;
                    break;
                }
                last = index + cycle.size();
            }
            if repeated && cycle.compare_from(0, &path.sub_path_from(self.graph, last)) {
                debug_assert_eq!(last, start);
                return true;
            }
        }
        false
    }

    pub fn add_cycled_edges(&mut self, path: &BidirectionalPath, pos: usize) {
        if pos < path.size() {
            let pair = self
                .paths
                .create_pair(self.graph, path.sub_path_from(self.graph, pos));
            self.visited_cycles.subscribe_pair(pair);
        }
    }
}

pub trait PathExtender {
    fn make_grow_step(
        &mut self,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool;
}

pub struct CompositeExtender<'a> {
    graph: &'a PathGraph,
    coverage: &'a Arc<GraphCoverageMap>,
    used: &'a UsedUniqueStorage<'a>,
    extenders: Vec<Box<dyn PathExtender + 'a>>,
}

impl<'a> CompositeExtender<'a> {
    pub fn new(
        graph: &'a PathGraph,
        coverage: &'a Arc<GraphCoverageMap>,
        used: &'a UsedUniqueStorage<'a>,
        extenders: Vec<Box<dyn PathExtender + 'a>>,
    ) -> Self {
        Self {
            graph,
            coverage,
            used,
            extenders,
        }
    }

    pub fn grow_all(&mut self, seeds: &PathContainer, result: &mut PathContainer) {
        result.clear();
        self.grow_all_paths(seeds, result);
        result.filter_empty_paths();
    }

    fn make_grow_step(
        &mut self,
        path: &BidirectionalPath,
        mut paths: Option<&mut PathContainer>,
    ) -> bool {
        self.extenders
            .iter_mut()
            .any(|extender| extender.make_grow_step(path, paths.as_deref_mut()))
    }

    pub fn grow_path(&mut self, path: &BidirectionalPath, mut paths: Option<&mut PathContainer>) {
        while self.make_grow_step(path, paths.as_deref_mut()) {}
    }

    fn grow_all_paths(&mut self, seeds: &PathContainer, result: &mut PathContainer) {
        for (seed, _) in seeds.iter() {
            if self.used.unique_check_enabled() {
                let mut was_used = false;
                for edge in seed.iter() {
                    if self.used.is_used_and_unique_by_path(edge, seed.get_id()) {
                        was_used = true;
                        break;
                    }
                    self.used.insert(edge, seed.get_id());
                }
                if was_used {
                    continue;
                }
            }

            if self.coverage.is_path_covered(seed) {
                continue;
            }
            let path = create_path(self.graph, result, self.coverage, seed);
            let conjugate = path.get_conj_path().expect("seed has a conjugate");
            for _ in 0..10 {
                let length = path.length();
                self.grow_path(&path, Some(result));
                self.grow_path(&conjugate, Some(result));
                if path.length() == length {
                    break;
                }
            }
        }
    }
}

use super::{
    extension_chooser::{EdgeContainer, ExtensionChooser, SharedExtensionChooser},
    gap_analyzer::SharedGapAnalyzer,
    weight_counter::EdgeWithDistance,
};
use crate::common::{alignment::gap_info::GapDescription, pipeline::graph_pack::GraphPack};

#[derive(Clone, Copy, Default)]
pub struct LoopResolutionOptions {
    pub insert_size: usize,
    pub investigate_short_loops: bool,
    pub use_short_loop_cov_resolver: bool,
    pub plasmid: bool,
}

trait GrowStep {
    fn make_simple_grow_step(
        &mut self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool;

    fn can_investigate_short_loop(&self) -> bool {
        false
    }

    fn resolve_short_loop_by_pi(
        &self,
        _: &LoopDetectingPathExtender<'_>,
        _: &BidirectionalPath,
    ) -> bool {
        false
    }
}

pub struct LoopDetectingPathExtender<'a> {
    graph: &'a PathGraph,
    flanking: FlankingCoverage,
    options: LoopResolutionOptions,
    detector: InsertSizeLoopDetector<'a>,
    used: &'a UsedUniqueStorage<'a>,
    coverage: &'a Arc<GraphCoverageMap>,
}

impl<'a> LoopDetectingPathExtender<'a> {
    fn new(
        graph: &'a PathGraph,
        flanking: FlankingCoverage,
        coverage: &'a Arc<GraphCoverageMap>,
        used: &'a UsedUniqueStorage<'a>,
        options: LoopResolutionOptions,
    ) -> Self {
        Self {
            graph,
            flanking,
            options,
            detector: InsertSizeLoopDetector::new(graph, options.insert_size),
            used,
            coverage,
        }
    }

    fn try_use_edge(&self, path: &BidirectionalPath, edge: EdgeId, gap: Gap) -> bool {
        self.used.try_use_edge(path, edge, gap)
    }

    fn detect_cycle(&mut self, path: &BidirectionalPath) -> bool {
        if let Some(pos) = self.detector.remove_cycle(path) {
            self.detector.add_cycled_edges(path, pos);
            return true;
        }
        false
    }

    fn detect_cycle_scaffolding(&self, path: &BidirectionalPath, edge: EdgeId) -> bool {
        let clone = path.clone();
        clone.push_back(self.graph, edge, Gap::default());
        self.detector.check_cycled_non_is(&clone)
    }

    fn resolve_short_loops(
        &self,
        path: &BidirectionalPath,
        estimator: impl ShortLoopEstimator,
    ) -> bool {
        let resolver = ShortLoopResolver::new(self.graph, estimator, self.options.plasmid);
        let mut last_length = path.length();
        let mut changed = false;
        while !path.is_empty()
            && LoopDetector::new(self.graph, path, self.coverage).edge_in_short_loop(path.back())
        {
            resolver.resolve_short_loop(path);
            let length = path.length();
            if length == last_length {
                return changed;
            }
            changed = true;
            last_length = length;
        }
        true
    }

    fn resolve_short_loop_by_cov(&self, path: &BidirectionalPath) -> bool {
        self.try_to_resolve_two_loops(path)
            || self.resolve_short_loops(path, CoverageLoopEstimator::new(self.graph, self.flanking))
    }

    pub fn try_to_resolve_hairpin(&self, path: &BidirectionalPath) -> bool {
        let size = path.size();
        if size < 4 {
            return false;
        }
        let graph = self.graph;
        let bridge = path.back();
        let other_bridge = path.at(size - 3);
        let entrance = path.at(size - 4);
        if bridge != graph.conjugate_edge(other_bridge)
            || graph.outgoing_edge_count(graph.edge_end(other_bridge)) != 2
        {
            return false;
        }
        let end = graph.edge_end(bridge);
        if graph.outgoing_edge_count(end) != 2 {
            return false;
        }
        if let Some(edge) = graph
            .outgoing_edges(end)
            .find(|&edge| edge != graph.conjugate_edge(entrance))
        {
            path.push_back(graph, edge, Gap::default());
            return true;
        }
        false
    }

    pub fn try_to_resolve_two_loops(&self, path: &BidirectionalPath) -> bool {
        let graph = self.graph;
        let last = path.back();
        let end = graph.edge_end(last);
        let start = graph.edge_start(last);
        let between = graph.get_edges_between(end, start);
        if between.len() != 2
            || graph.outgoing_edge_count(end) != 2
            || graph.incoming_edge_count(start) != 2
            || graph.incoming_edge_count(end) != 1
            || graph.outgoing_edge_count(start) != 1
        {
            return false;
        }
        let size = path.size();
        if size >= 3 && path.at(size - 3) == last {
            if size >= 5 && path.front() == last {
                path.get_conj_path()
                    .expect("path has a conjugate")
                    .pop_back(graph);
            }
            return false;
        }
        let coverage_first = CoverageIndex.coverage(graph, between[0]);
        let coverage_second = CoverageIndex.coverage(graph, between[1]);
        if coverage_first > 1.3 * coverage_second || coverage_second > 1.3 * coverage_first {
            return false;
        }
        if size == 1 {
            path.push_back(graph, between[0], Gap::default());
            path.push_back(graph, last, Gap::default());
            path.push_back(graph, between[1], Gap::default());
        } else {
            let alternative = usize::from(between[0] == path.at(size - 2));
            path.push_back(graph, between[alternative], Gap::default());
            path.push_back(graph, last, Gap::default());
        }
        true
    }

    fn try_to_resolve_short_loop(
        &self,
        hooks: &impl GrowStep,
        path: &BidirectionalPath,
    ) -> Option<bool> {
        if path.is_empty()
            || !self.options.investigate_short_loops
            || !(self.options.use_short_loop_cov_resolver || hooks.can_investigate_short_loop())
        {
            return None;
        }
        let loop_detector = LoopDetector::new(self.graph, path, self.coverage);
        if !loop_detector.edge_in_short_loop(path.back()) {
            if !loop_detector.prev_edge_in_short_loop() {
                return None;
            }
            path.pop_back(self.graph);
        }
        Some(if self.options.use_short_loop_cov_resolver {
            self.resolve_short_loop_by_cov(path)
        } else {
            hooks.resolve_short_loop_by_pi(self, path)
        })
    }

    fn make_grow_step(
        &mut self,
        hooks: &mut impl GrowStep,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool {
        if path.is_empty()
            || path.is_cycle()
            || self.detector.in_existing_loop(path)
            || self.detect_cycle(path)
        {
            return false;
        }
        if self.try_to_resolve_two_loops(path) || self.try_to_resolve_hairpin(path) {
            return true;
        }
        if self.options.use_short_loop_cov_resolver
            && let Some(result) = self.try_to_resolve_short_loop(hooks, path)
        {
            return result;
        }
        let grown = hooks.make_simple_grow_step(self, path, paths);
        if self.detect_cycle(path) {
            return false;
        }
        self.try_to_resolve_short_loop(hooks, path).unwrap_or(grown)
    }
}

pub struct SimpleExtender<'a> {
    base: LoopDetectingPathExtender<'a>,
    growth: SimpleGrowStep<'a>,
}

struct SimpleGrowStep<'a> {
    chooser: SharedExtensionChooser<'a>,
    weight_threshold: f64,
    multi: bool,
}

impl<'a> SimpleExtender<'a> {
    pub fn new(
        pack: &'a GraphPack,
        coverage: &'a Arc<GraphCoverageMap>,
        used: &'a UsedUniqueStorage<'a>,
        chooser: SharedExtensionChooser<'a>,
        options: LoopResolutionOptions,
        weight_threshold: f64,
    ) -> Self {
        Self {
            base: LoopDetectingPathExtender::new(
                &pack.graph,
                pack.flanking_coverage,
                coverage,
                used,
                options,
            ),
            growth: SimpleGrowStep {
                chooser,
                weight_threshold,
                multi: false,
            },
        }
    }

    pub fn extension_chooser(&self) -> &SharedExtensionChooser<'a> {
        &self.growth.chooser
    }
}

impl PathExtender for SimpleExtender<'_> {
    fn make_grow_step(
        &mut self,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool {
        self.base.make_grow_step(&mut self.growth, path, paths)
    }
}

impl SimpleGrowStep<'_> {
    fn find_following_edges(&self, graph: &PathGraph, path: &BidirectionalPath) -> EdgeContainer {
        graph
            .outgoing_edges(graph.edge_end(path.back()))
            .map(|edge| EdgeWithDistance::new(edge, 0, None))
            .collect()
    }

    fn blocks_short_loop(
        &self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        edge: EdgeId,
    ) -> bool {
        let detector = LoopDetector::new(base.graph, path, base.coverage);
        !base.options.investigate_short_loops
            && (detector.edge_in_short_loop(path.back()) || detector.edge_in_short_loop(edge))
            && self.chooser.weight_counter_based()
    }

    fn filter_candidates(
        &self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
    ) -> Option<EdgeContainer> {
        if path.is_empty() {
            return None;
        }
        let candidates = self.find_following_edges(base.graph, path);
        if candidates.len() == 1 && self.blocks_short_loop(base, path, candidates[0].edge) {
            return None;
        }
        Some(self.chooser.filter(path, &candidates))
    }

    fn add_candidates(
        &self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        mut candidates: EdgeContainer,
    ) -> bool {
        if candidates.len() != 1 {
            return false;
        }
        let candidate = candidates.pop().expect("one candidate");
        if self.blocks_short_loop(base, path, candidate.edge) {
            return false;
        }
        base.try_use_edge(
            path,
            candidate.edge,
            Gap::with_sequence(candidate.gap_sequence, candidate.distance),
        )
    }

    fn add_multiple_candidates(
        &self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
        candidates: EdgeContainer,
    ) -> bool {
        let Some(last) = candidates.last() else {
            return false;
        };
        if self.blocks_short_loop(base, path, last.edge) {
            return false;
        }
        let graph = base.graph;
        match candidates.as_slice() {
            [candidate] => path.push_back(graph, candidate.edge, Gap::new(candidate.distance)),
            [first, second]
                if graph.edge_start(first.edge) == graph.edge_start(second.edge)
                    && graph.edge_end(first.edge) == graph.edge_end(second.edge) =>
            {
                let Some(paths) = paths else { return false };
                let alternate = paths.create(graph, path.clone());
                alternate.push_back(graph, second.edge, Gap::new(second.distance));
                path.push_back(graph, first.edge, Gap::new(first.distance));
            }
            _ => return false,
        }
        true
    }
}

impl GrowStep for SimpleGrowStep<'_> {
    fn make_simple_grow_step(
        &mut self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool {
        let Some(candidates) = self.filter_candidates(base, path) else {
            return false;
        };
        if self.multi {
            self.add_multiple_candidates(base, path, paths, candidates)
        } else {
            self.add_candidates(base, path, candidates)
        }
    }

    fn can_investigate_short_loop(&self) -> bool {
        self.chooser.weight_counter_based()
    }

    fn resolve_short_loop_by_pi(
        &self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
    ) -> bool {
        self.chooser.wc().is_some_and(|weights| {
            base.resolve_short_loops(
                path,
                CombinedLoopEstimator::new(
                    base.graph,
                    base.flanking,
                    weights.as_ref(),
                    self.weight_threshold,
                ),
            )
        })
    }
}

pub struct MultiExtender<'a>(SimpleExtender<'a>);

impl<'a> MultiExtender<'a> {
    pub fn new(
        pack: &'a GraphPack,
        coverage: &'a Arc<GraphCoverageMap>,
        used: &'a UsedUniqueStorage<'a>,
        chooser: SharedExtensionChooser<'a>,
        options: LoopResolutionOptions,
        weight_threshold: f64,
    ) -> Self {
        let mut extender =
            SimpleExtender::new(pack, coverage, used, chooser, options, weight_threshold);
        extender.growth.multi = true;
        Self(extender)
    }
}

impl PathExtender for MultiExtender<'_> {
    fn make_grow_step(
        &mut self,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool {
        self.0.make_grow_step(path, paths)
    }
}

pub struct ScaffoldingPathExtender<'a> {
    base: LoopDetectingPathExtender<'a>,
    growth: ScaffoldingGrowStep<'a>,
}

struct ScaffoldingGrowStep<'a> {
    chooser: SharedExtensionChooser<'a>,
    strict: Option<(SharedExtensionChooser<'a>, i32)>,
    gap_analyzer: SharedGapAnalyzer<'a>,
    sources: EdgeContainer,
    avoid_rc_connections: bool,
    check_sink: bool,
}

impl<'a> ScaffoldingPathExtender<'a> {
    pub fn new(
        pack: &'a GraphPack,
        coverage: &'a Arc<GraphCoverageMap>,
        used: &'a UsedUniqueStorage<'a>,
        chooser: SharedExtensionChooser<'a>,
        gap_analyzer: SharedGapAnalyzer<'a>,
        insert_size: usize,
        investigate_short_loops: bool,
        avoid_rc_connections: bool,
        check_sink: bool,
    ) -> Self {
        let options = LoopResolutionOptions {
            insert_size,
            investigate_short_loops,
            ..LoopResolutionOptions::default()
        };
        Self {
            base: LoopDetectingPathExtender::new(
                &pack.graph,
                pack.flanking_coverage,
                coverage,
                used,
                options,
            ),
            growth: ScaffoldingGrowStep {
                chooser,
                strict: None,
                gap_analyzer,
                sources: ScaffoldingGrowStep::init_sources(&pack.graph),
                avoid_rc_connections,
                check_sink,
            },
        }
    }

    pub fn extension_chooser(&self) -> &SharedExtensionChooser<'a> {
        &self.growth.chooser
    }
}

impl PathExtender for ScaffoldingPathExtender<'_> {
    fn make_grow_step(
        &mut self,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool {
        self.base.make_grow_step(&mut self.growth, path, paths)
    }
}

impl ScaffoldingGrowStep<'_> {
    fn init_sources(graph: &PathGraph) -> EdgeContainer {
        graph
            .edges()
            .filter(|&edge| graph.incoming_edge_count(graph.edge_start(edge)) == 0)
            .map(|edge| EdgeWithDistance::new(edge, 0, None))
            .collect()
    }

    fn is_sink(graph: &PathGraph, edge: EdgeId) -> bool {
        graph.outgoing_edge_count(graph.edge_end(edge)) == 0
    }

    fn convert_gap_description(graph: &PathGraph, description: &GapDescription) -> Gap {
        if description.estimated_dist() == GapDescription::INVALID_GAP {
            return Gap::invalid();
        }
        let previous = description.left_trim() as u32;
        let current = description.right_trim() as u32;
        let length = description.estimated_dist() + graph.master().k() as i32
            - previous as i32
            - current as i32;
        Gap::with_details(length, Trash { previous, current }, false, None)
    }

    fn normalize_gap(graph: &PathGraph, mut gap: Gap) -> Gap {
        let overlap = gap.overlap_after_trim(graph.master().k() as usize);
        if overlap > 0 {
            gap.trash.current += overlap as u32;
        }
        gap
    }

    fn make_simple_grow_step_for_chooser(
        &self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        chooser: &dyn ExtensionChooser<'_>,
        min_overlap: Option<i32>,
    ) -> bool {
        let graph = base.graph;
        if path.is_empty() || (self.check_sink && !Self::is_sink(graph, path.back())) {
            return false;
        }
        let candidates = chooser.filter(path, &self.sources);
        let [candidate] = candidates.as_slice() else {
            return false;
        };
        let edge = candidate.edge;
        let last = path.back();
        if edge == last
            || (self.avoid_rc_connections && edge == graph.conjugate_edge(last))
            || base.detect_cycle_scaffolding(path, edge)
        {
            return false;
        }

        let k = graph.master().k() as i32;
        let gap = if self.check_sink {
            let input = GapDescription::new(last, edge, candidate.distance - k, 0, 0);
            let fixed = self.gap_analyzer.fix_gap(&input);
            let gap = Self::convert_gap_description(graph, &fixed);
            if gap.gap == Gap::INVALID_GAP
                || min_overlap.is_some_and(|minimum| gap.overlap_after_trim(k as usize) < minimum)
            {
                return false;
            }
            gap
        } else {
            assert!(candidate.distance > k);
            Gap::with_details(candidate.distance, Trash::default(), false, None)
        };
        base.try_use_edge(path, edge, Self::normalize_gap(graph, gap))
    }
}

impl GrowStep for ScaffoldingGrowStep<'_> {
    fn make_simple_grow_step(
        &mut self,
        base: &LoopDetectingPathExtender<'_>,
        path: &BidirectionalPath,
        _: Option<&mut PathContainer>,
    ) -> bool {
        if let Some((strict_chooser, min_overlap)) = &self.strict {
            self.make_simple_grow_step_for_chooser(
                base,
                path,
                self.chooser.as_ref(),
                Some(*min_overlap),
            ) || self.make_simple_grow_step_for_chooser(base, path, strict_chooser.as_ref(), None)
        } else {
            self.make_simple_grow_step_for_chooser(base, path, self.chooser.as_ref(), None)
        }
    }
}

pub struct RnaScaffoldingPathExtender<'a>(ScaffoldingPathExtender<'a>);

impl<'a> RnaScaffoldingPathExtender<'a> {
    pub fn new(
        pack: &'a GraphPack,
        coverage: &'a Arc<GraphCoverageMap>,
        used: &'a UsedUniqueStorage<'a>,
        chooser: SharedExtensionChooser<'a>,
        strict_chooser: SharedExtensionChooser<'a>,
        gap_analyzer: SharedGapAnalyzer<'a>,
        insert_size: usize,
        investigate_short_loops: bool,
        min_overlap: i32,
    ) -> Self {
        let mut extender = ScaffoldingPathExtender::new(
            pack,
            coverage,
            used,
            chooser,
            gap_analyzer,
            insert_size,
            investigate_short_loops,
            true,
            true,
        );
        extender.growth.strict = Some((strict_chooser, min_overlap));
        Self(extender)
    }
}

impl PathExtender for RnaScaffoldingPathExtender<'_> {
    fn make_grow_step(
        &mut self,
        path: &BidirectionalPath,
        paths: Option<&mut PathContainer>,
    ) -> bool {
        self.0.make_grow_step(path, paths)
    }
}
