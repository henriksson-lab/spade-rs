// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::{Arc, RwLock, Weak};

use crate::common::alignment::rna::ss_coverage::SsCoverageStorage;
use crate::common::assembly_graph::components::graph_component::GraphComponent;
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::{EdgeId, VertexId};
use crate::common::assembly_graph::paths::bidirectional_path::{
    BidirectionalPath, PathGraph, equal_begins, equal_ends, first_not_equal_position,
    last_not_equal_position,
};
use crate::common::math::xmath::{eq, ge, gr, le, ls, round};

use super::pe_utils::GraphCoverageMap;
use super::weight_counter::{
    CoverageAwareIdealInfoProvider, EdgeWithDistance, SharedWeightCounter, WeightCounter,
};

pub type EdgeContainer = Vec<EdgeWithDistance>;
pub type AlternativeContainer = Vec<(f64, EdgeWithDistance)>;

pub struct PathAnalyzer<'g> {
    graph: &'g PathGraph,
}

impl<'g> PathAnalyzer<'g> {
    pub fn new(graph: &'g PathGraph) -> Self {
        Self { graph }
    }

    pub fn remove_trivial(
        &self,
        path: &BidirectionalPath,
        excluded: &mut BTreeSet<usize>,
        exclude_bulges: bool,
    ) {
        if exclude_bulges {
            self.exclude_trivial_with_bulges(path, excluded);
        } else {
            self.exclude_trivial(path, excluded, -1);
        }
    }

    pub fn exclude_trivial(
        &self,
        path: &BidirectionalPath,
        excluded: &mut BTreeSet<usize>,
        from: i32,
    ) -> i32 {
        let mut i = if from == -1 {
            path.size() as i32 - 1
        } else {
            from
        };
        if i < 0 || i as usize >= path.size() {
            return i;
        }
        let mut vertex = self.graph.edge_end(path.at(i as usize));
        while i >= 0 && self.graph.incoming_edge_count(vertex) == 1 {
            let edge = self
                .graph
                .incoming_edges(vertex)
                .next()
                .expect("unique incoming edge");
            vertex = self.graph.edge_start(edge);
            excluded.insert(i as usize);
            i -= 1;
        }
        i
    }

    pub fn exclude_trivial_with_bulges(
        &self,
        path: &BidirectionalPath,
        excluded: &mut BTreeSet<usize>,
    ) -> i32 {
        if path.is_empty() {
            return 0;
        }
        let mut i = path.size() as i32 - 1;
        while i >= 0 {
            i = self.exclude_trivial(path, excluded, i);
            if i < 0 || !self.is_bulge(path.at(i as usize)) {
                break;
            }
            i -= 1;
        }
        i
    }

    fn is_bulge(&self, edge: EdgeId) -> bool {
        let start = self.graph.edge_start(edge);
        let end = self.graph.edge_end(edge);
        self.graph
            .incoming_edges(end)
            .all(|other| self.graph.edge_start(other) == start)
    }
}

pub struct PreserveSimplePathsAnalyzer<'g> {
    base: PathAnalyzer<'g>,
}

impl<'g> PreserveSimplePathsAnalyzer<'g> {
    pub fn new(graph: &'g PathGraph) -> Self {
        Self {
            base: PathAnalyzer::new(graph),
        }
    }

    pub fn exclude_trivial(
        &self,
        path: &BidirectionalPath,
        excluded: &mut BTreeSet<usize>,
        from: i32,
    ) -> i32 {
        let i = self.base.exclude_trivial(path, excluded, from);
        if i == -1 {
            excluded.clear();
            if from == -1 {
                path.size() as i32 - 1
            } else {
                from
            }
        } else {
            i
        }
    }

    pub fn exclude_trivial_with_bulges(
        &self,
        path: &BidirectionalPath,
        excluded: &mut BTreeSet<usize>,
    ) -> i32 {
        if path.is_empty() {
            return 0;
        }
        let mut i = path.size() as i32 - 1;
        let mut has_bulge = false;
        while i >= 0 {
            i = self.base.exclude_trivial(path, excluded, i);
            if i >= 0 {
                has_bulge = self.base.is_bulge(path.at(i as usize));
                i -= 1;
            }
        }
        if !has_bulge && i == -1 {
            excluded.clear();
            i = path.size() as i32 - 1;
        }
        i
    }

    pub fn remove_trivial(
        &self,
        path: &BidirectionalPath,
        excluded: &mut BTreeSet<usize>,
        exclude_bulges: bool,
    ) {
        if exclude_bulges {
            self.exclude_trivial_with_bulges(path, excluded);
        } else {
            self.exclude_trivial(path, excluded, -1);
        }
    }
}

pub trait ExtensionChooserListener: Send + Sync {
    fn extension_chosen(&self, weight: f64);
    fn alternatives_chosen(&self, alternatives: &AlternativeContainer);
}

pub type SharedExtensionChooser<'a> = Arc<dyn ExtensionChooser<'a> + 'a>;

pub trait ExtensionChooser<'a>: Send + Sync {
    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer;

    fn base(&self) -> &ExtensionChooserBase<'a>;

    fn weight_counter_based(&self) -> bool {
        self.base().weight_counter.is_some()
    }

    fn wc(&self) -> Option<SharedWeightCounter<'a>> {
        self.base().weight_counter.clone()
    }

    fn check_threshold(&self, weight: f64) -> bool {
        ge(weight, self.base().weight_threshold)
    }

    fn subscribe(&self, listener: &Arc<dyn ExtensionChooserListener>) {
        self.base()
            .listeners
            .write()
            .expect("extension chooser listeners")
            .push(Arc::downgrade(listener));
    }

    fn notify_all(&self, weight: f64) {
        self.base()
            .notify(|listener| listener.extension_chosen(weight));
    }

    fn notify_all_alternatives(&self, alternatives: &AlternativeContainer) {
        self.base()
            .notify(|listener| listener.alternatives_chosen(alternatives));
    }
}

pub struct ExtensionChooserBase<'a> {
    graph: &'a PathGraph,
    weight_counter: Option<SharedWeightCounter<'a>>,
    weight_threshold: f64,
    listeners: RwLock<Vec<Weak<dyn ExtensionChooserListener>>>,
}

impl<'a> ExtensionChooserBase<'a> {
    pub fn new(
        graph: &'a PathGraph,
        weight_counter: Option<SharedWeightCounter<'a>>,
        weight_threshold: f64,
    ) -> Self {
        Self {
            graph,
            weight_counter,
            weight_threshold,
            listeners: RwLock::default(),
        }
    }

    fn weight_counter(&self) -> &dyn WeightCounter {
        self.weight_counter
            .as_deref()
            .expect("extension chooser weight counter")
    }

    fn notify(&self, operation: impl Fn(&dyn ExtensionChooserListener)) {
        let listeners: Vec<_> = self
            .listeners
            .read()
            .expect("extension chooser listeners")
            .iter()
            .filter_map(Weak::upgrade)
            .collect();
        for listener in listeners {
            operation(listener.as_ref());
        }
    }

    pub fn ideal_info(&self, first: EdgeId, second: EdgeId, distance: i32, additive: bool) -> f64 {
        self.weight_counter()
            .paired_library()
            .ideal_paired_info(first, second, distance, additive)
    }

    pub fn has_ideal_info(&self, first: EdgeId, second: EdgeId, distance: i32) -> bool {
        gr(self.ideal_info(first, second, distance, false), 0.0)
    }

    pub fn path_has_ideal_info(&self, path: &BidirectionalPath, edge: EdgeId, gap: i32) -> bool {
        (0..path.size()).rev().any(|i| {
            self.has_ideal_info(
                path.at(i),
                edge,
                (path.length_at(i) as i32).wrapping_add(gap),
            )
        })
    }
}

pub struct JointExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    first: SharedExtensionChooser<'a>,
    second: SharedExtensionChooser<'a>,
}

impl<'a> JointExtensionChooser<'a> {
    pub fn new(
        graph: &'a PathGraph,
        first: SharedExtensionChooser<'a>,
        second: SharedExtensionChooser<'a>,
    ) -> Self {
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
            first,
            second,
        }
    }
}

impl<'a> ExtensionChooser<'a> for JointExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        let first = self.first.filter(path, edges);
        let second = self.second.filter(path, edges);
        let mut result = Vec::new();
        for first in first {
            for second in &second {
                if first.edge == second.edge {
                    assert_eq!(first.distance, second.distance);
                    result.push(first.clone());
                }
            }
        }
        result
    }
}

pub struct TrivialExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
}

impl<'a> TrivialExtensionChooser<'a> {
    pub fn new(graph: &'a PathGraph) -> Self {
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
        }
    }
}

impl<'a> ExtensionChooser<'a> for TrivialExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, _: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        if edges.len() == 1 {
            edges.to_vec()
        } else {
            Vec::new()
        }
    }
}

pub struct SimpleCoverageExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    coverage_storage: &'a SsCoverageStorage,
    coverage_margin: f64,
    max_coverage_variation: f64,
    min_upper_coverage: f64,
}

impl<'a> SimpleCoverageExtensionChooser<'a> {
    pub fn new(
        coverage_storage: &'a SsCoverageStorage,
        graph: &'a PathGraph,
        coverage_margin: f64,
        max_coverage_variation: f64,
        min_upper_coverage: f64,
    ) -> Self {
        assert!(gr(coverage_margin, 1.0));
        assert!(gr(max_coverage_variation, 1.0));
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
            coverage_storage,
            coverage_margin,
            max_coverage_variation,
            min_upper_coverage,
        }
    }

    fn filter_at_split(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance; 2],
        split: usize,
        reverse: bool,
    ) -> EdgeContainer {
        let graph = self.base.graph;
        let path_edge = path.at(split - 1);
        let other_edge = self.get_other_edge_at_split(graph.edge_end(path_edge), path_edge);
        let (first, second) = (edges[0].edge, edges[1].edge);
        let cov = |edge| self.coverage_storage.get_coverage(graph, edge, reverse);
        let (path_cov, other_cov) = (cov(path_edge), cov(other_edge));
        let (first_cov, second_cov) = (cov(first), cov(second));
        if Self::is_coverage_similar(path_cov, other_cov, self.coverage_margin)
            || Self::is_coverage_similar(first_cov, second_cov, self.coverage_margin)
        {
            return Vec::new();
        }

        let (low_path, high_path) = (path_cov.min(other_cov), path_cov.max(other_cov));
        let (low_extension, high_extension) =
            (first_cov.min(second_cov), first_cov.max(second_cov));
        if !self.is_enough_coverage(low_path, high_path)
            || !self.is_enough_coverage(low_extension, high_extension)
        {
            return Vec::new();
        }

        let extension = if gr(path_cov, other_cov) {
            Self::is_coverage_similar(high_path, high_extension, self.max_coverage_variation)
                .then_some(if gr(first_cov, second_cov) {
                    first
                } else {
                    second
                })
        } else {
            Self::is_coverage_similar(low_path, low_extension, self.max_coverage_variation)
                .then_some(if ls(first_cov, second_cov) {
                    first
                } else {
                    second
                })
        };
        extension
            .into_iter()
            .map(|edge| EdgeWithDistance::new(edge, 0, None))
            .collect()
    }

    fn is_enough_coverage(&self, low: f64, high: f64) -> bool {
        eq(low, 0.0) || ge(high, self.min_upper_coverage)
    }

    fn is_coverage_similar(first: f64, second: f64, threshold: f64) -> bool {
        if eq(first, 0.0) || eq(second, 0.0) {
            return false;
        }
        let ratio = if gr(first, second) {
            first / second
        } else {
            second / first
        };
        le(ratio, threshold)
    }

    fn get_other_edge_at_split(&self, split: VertexId, edge: EdgeId) -> EdgeId {
        let graph = self.base.graph;
        assert_eq!(graph.incoming_edge_count(split), 2);
        graph
            .incoming_edges(split)
            .find(|&other| other != edge)
            .expect("other edge at coverage split")
    }
}

impl<'a> ExtensionChooser<'a> for SimpleCoverageExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        let Ok(edges) = <&[EdgeWithDistance; 2]>::try_from(edges) else {
            return Vec::new();
        };
        let graph = self.base.graph;
        let Some(split) = (1..path.size())
            .rev()
            .find(|&i| graph.incoming_edge_count(graph.edge_start(path.at(i))) == 2)
        else {
            return Vec::new();
        };
        let edge = path.at(split - 1);
        let reverse = ls(
            self.coverage_storage.get_coverage(graph, edge, false),
            self.coverage_storage.get_coverage(graph, edge, true),
        );
        self.filter_at_split(path, edges, split, reverse)
    }
}

pub struct ExcludingExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    analyzer: PathAnalyzer<'a>,
    priority: f64,
}

impl<'a> ExcludingExtensionChooser<'a> {
    pub fn new(
        graph: &'a PathGraph,
        weight_counter: SharedWeightCounter<'a>,
        analyzer: PathAnalyzer<'a>,
        weight_threshold: f64,
        priority: f64,
    ) -> Self {
        Self {
            base: ExtensionChooserBase::new(graph, Some(weight_counter), weight_threshold),
            analyzer,
            priority,
        }
    }

    fn find_weights(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &BTreeSet<usize>,
    ) -> AlternativeContainer {
        let mut weights: AlternativeContainer = edges
            .iter()
            .map(|edge| {
                (
                    self.base
                        .weight_counter()
                        .count_weight(path, edge.edge, excluded, 0),
                    edge.clone(),
                )
            })
            .collect();
        weights.sort_by(|first, second| first.0.partial_cmp(&second.0).unwrap_or(Ordering::Equal));
        self.notify_all_alternatives(&weights);
        weights
    }

    fn find_possible_edges(&self, weights: AlternativeContainer, max_weight: f64) -> EdgeContainer {
        let bound = max_weight / self.priority;
        let first = weights.partition_point(|(weight, _)| *weight < bound);
        weights
            .into_iter()
            .skip(first)
            .map(|(_, edge)| edge)
            .collect()
    }

    fn find_filtered_edges(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &BTreeSet<usize>,
    ) -> EdgeContainer {
        let weights = self.find_weights(path, edges, excluded);
        let max_weight = weights.last().expect("extension chooser weights").0;
        if self.check_threshold(max_weight) {
            self.find_possible_edges(weights, max_weight)
        } else {
            Vec::new()
        }
    }

    pub fn exclude_edges(
        &self,
        path: &BidirectionalPath,
        _: &[EdgeWithDistance],
        excluded: &mut BTreeSet<usize>,
    ) {
        self.analyzer.remove_trivial(path, excluded, true);
    }

    fn filter_with(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        exclude: impl FnOnce(&mut BTreeSet<usize>),
    ) -> EdgeContainer {
        if edges.is_empty() {
            return Vec::new();
        }
        let mut excluded = BTreeSet::new();
        exclude(&mut excluded);
        self.find_filtered_edges(path, edges, &excluded)
    }

    fn exclude_without_ideal_info(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &mut BTreeSet<usize>,
    ) {
        for index in (0..path.size()).rev() {
            if !excluded.contains(&index)
                && edges.iter().any(|edge| {
                    !self.base.has_ideal_info(
                        path.at(index),
                        edge.edge,
                        path.length_at(index) as i32,
                    )
                })
            {
                excluded.insert(index);
            }
        }
    }
}

impl<'a> ExtensionChooser<'a> for ExcludingExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        self.filter_with(path, edges, |excluded| {
            self.exclude_edges(path, edges, excluded)
        })
    }
}

macro_rules! excluding_chooser {
    ($chooser:ident) => {
        pub struct $chooser<'a> {
            base: ExcludingExtensionChooser<'a>,
        }

        impl<'a> $chooser<'a> {
            pub fn new(
                graph: &'a PathGraph,
                weight_counter: SharedWeightCounter<'a>,
                weight_threshold: f64,
                priority: f64,
            ) -> Self {
                Self {
                    base: ExcludingExtensionChooser::new(
                        graph,
                        weight_counter,
                        PathAnalyzer::new(graph),
                        weight_threshold,
                        priority,
                    ),
                }
            }
        }

        impl<'a> ExtensionChooser<'a> for $chooser<'a> {
            fn base(&self) -> &ExtensionChooserBase<'a> {
                self.base.base()
            }

            fn filter(
                &self,
                path: &BidirectionalPath,
                edges: &[EdgeWithDistance],
            ) -> EdgeContainer {
                self.base.filter_with(path, edges, |excluded| {
                    self.exclude_edges(path, edges, excluded)
                })
            }
        }
    };
}

excluding_chooser!(SimpleExtensionChooser);
excluding_chooser!(IdealBasedExtensionChooser);
excluding_chooser!(RnaExtensionChooser);
excluding_chooser!(LongEdgeExtensionChooser);

impl SimpleExtensionChooser<'_> {
    fn exclude_edges(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &mut BTreeSet<usize>,
    ) {
        self.base.exclude_edges(path, edges, excluded);
        if edges.len() < 2 {
            return;
        }
        self.base.exclude_without_ideal_info(path, edges, excluded);
        let mut counts = BTreeMap::<_, usize>::new();
        for edge in edges {
            for index in self
                .base
                .base
                .weight_counter()
                .pair_info_exist(path, edge.edge, 0)
            {
                *counts.entry(index).or_default() += 1;
            }
        }
        excluded.extend(
            counts
                .into_iter()
                .filter_map(|(index, count)| (count == edges.len()).then_some(index)),
        );
    }
}

impl IdealBasedExtensionChooser<'_> {
    fn exclude_edges(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &mut BTreeSet<usize>,
    ) {
        assert!(excluded.is_empty());
        self.base.exclude_without_ideal_info(path, edges, excluded);
    }
}

impl RnaExtensionChooser<'_> {
    fn exclude_edges(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &mut BTreeSet<usize>,
    ) {
        self.base.exclude_edges(path, edges, excluded);
        if edges.len() < 2 || path.is_empty() {
            return;
        }
        let graph = self.base.base.graph;
        for index in (1..path.size()).rev() {
            if graph.incoming_edge_count(graph.edge_start(path.at(index))) > 1 {
                return;
            }
            excluded.insert(index);
        }
        excluded.clear();
    }
}

impl LongEdgeExtensionChooser<'_> {
    fn exclude_edges(
        &self,
        path: &BidirectionalPath,
        edges: &[EdgeWithDistance],
        excluded: &mut BTreeSet<usize>,
    ) {
        self.base.exclude_edges(path, edges, excluded);
        if edges.len() < 2 {
            return;
        }
        let graph = self.base.base.graph;
        for index in (0..path.size()).rev() {
            if graph.edge_length(path.at(index)) < 200 {
                excluded.insert(index);
            }
        }
    }
}

pub struct ScaffoldingExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    raw_weight_threshold: f64,
    clustered_weight_threshold: f64,
    is_scatter_coeff: f64,
    relative_cutoff: f64,
    k: usize,
}

impl<'a> ScaffoldingExtensionChooser<'a> {
    pub fn new(
        graph: &'a Graph,
        weight_counter: SharedWeightCounter<'a>,
        clustered_weight_threshold: f64,
        is_scatter_coeff: f64,
        relative_cutoff: f64,
    ) -> Self {
        Self::with_optional_counter(
            graph,
            Some(weight_counter),
            clustered_weight_threshold,
            is_scatter_coeff,
            relative_cutoff,
        )
    }

    pub(super) fn with_optional_counter(
        graph: &'a Graph,
        weight_counter: Option<SharedWeightCounter<'a>>,
        clustered_weight_threshold: f64,
        is_scatter_coeff: f64,
        relative_cutoff: f64,
    ) -> Self {
        Self {
            base: ExtensionChooserBase::new(graph, weight_counter, -1.0),
            raw_weight_threshold: 0.0,
            clustered_weight_threshold,
            is_scatter_coeff,
            relative_cutoff,
            k: graph.k() as usize,
        }
    }

    fn add_info_from_edge(
        &self,
        distances: &[i32],
        weights: &[f64],
        histogram: &mut Vec<(i32, f64)>,
        suffix: usize,
    ) {
        for (&distance, &weight) in distances.iter().zip(weights) {
            if ge(weight, self.raw_weight_threshold) {
                histogram.push((distance.wrapping_sub(suffix as i32), weight));
            }
        }
    }

    fn count_mean(histogram: &[(i32, f64)]) -> i32 {
        let mut distance = 0.0;
        let mut sum = 0.0;
        for &(value, weight) in histogram {
            distance += f64::from(value) * weight;
            sum += weight;
        }
        (distance / sum).round() as i32
    }

    fn count_average_distances(&self, path: &BidirectionalPath, edge: EdgeId) -> Vec<(i32, f64)> {
        let mut histogram = Vec::new();
        let library = self.base.weight_counter().paired_library();
        for index in 0..path.size() {
            let mut distances = Vec::new();
            let mut weights = Vec::new();
            library.count_distances(path.at(index), edge, &mut distances, &mut weights);
            self.add_info_from_edge(&distances, &weights, &mut histogram, path.length_at(index));
        }
        histogram
    }

    fn find_best_fitted_edges_for_clustered(
        &self,
        path: &BidirectionalPath,
        edges: &BTreeSet<EdgeId>,
    ) -> EdgeContainer {
        let mut result = Vec::new();
        for &edge in edges {
            let histogram = self.count_average_distances(path, edge);
            let sum = histogram.iter().map(|(_, weight)| weight).sum::<f64>();
            if ls(sum, self.clustered_weight_threshold) || sum == 0.0 {
                continue;
            }

            let gap = Self::count_mean(&histogram);
            if gr(self.relative_cutoff, 0.0)
                && ls(
                    sum / self.count_ideal_info(path, edge, gap),
                    self.relative_cutoff,
                )
            {
                continue;
            }
            if self.base.path_has_ideal_info(path, edge, gap) {
                result.push(EdgeWithDistance::new(edge, gap, None));
            }
        }
        result
    }

    fn find_candidates(&self, path: &BidirectionalPath) -> BTreeSet<EdgeId> {
        let graph = self.base.graph;
        let library = self.base.weight_counter().paired_library();
        let mut candidates = BTreeSet::new();
        let scatter = round(library.get_is_var() * self.is_scatter_coeff) as i32;
        let mut jumping = BTreeSet::new();
        let max_insert_size = library.get_is_max();
        for index in (0..path.size()).rev() {
            let edge = path.at(index);
            let suffix = path.length_at(index);
            if suffix.wrapping_sub(graph.edge_length(edge)) > max_insert_size {
                break;
            }
            let d_min = (suffix as i32).wrapping_sub(scatter).max(0);
            let d_max = (suffix as i32)
                .wrapping_add(max_insert_size as i32)
                .wrapping_add(scatter);
            library.find_jump_edges(edge, &mut jumping, d_min, d_max, 0);
            candidates.extend(
                jumping
                    .iter()
                    .copied()
                    .filter(|&edge| graph.incoming_edge_count(graph.edge_start(edge)) == 0),
            );
        }
        candidates
    }

    pub fn count_ideal_info(&self, path: &BidirectionalPath, edge: EdgeId, gap: i32) -> f64 {
        let mut sum = 0.0;
        for i in (0..path.size()).rev() {
            let distance = (path.length_at(i) as i32).wrapping_add(gap);
            sum += self.base.ideal_info(path.at(i), edge, distance, false);
        }
        let graph = self.base.graph;
        let average = (CoverageIndex.coverage(graph, path.back())
            + CoverageIndex.coverage(graph, edge))
            / 2.0;
        let read_length = self.base.weight_counter().paired_library().get_rl();
        let correction = average / ((read_length as f64 - self.k as f64) * 2.0);
        sum * correction
    }
}

impl<'a> ExtensionChooser<'a> for ScaffoldingExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        if edges.is_empty() || path.is_empty() {
            return Vec::new();
        }
        let mut candidates = self.find_candidates(path);
        for edge in path.iter() {
            candidates.remove(&edge);
        }
        self.find_best_fitted_edges_for_clustered(path, &candidates)
    }
}

pub fn edge_with_weight_compare_reverse<T>(first: &(T, f64), second: &(T, f64)) -> Ordering {
    second.1.partial_cmp(&first.1).unwrap_or(Ordering::Equal)
}

fn paths_covering(coverage: &GraphCoverageMap, edge: EdgeId) -> Vec<BidirectionalPath> {
    coverage
        .get_covering_paths(edge)
        .iter()
        .filter_map(|path| path.upgrade())
        .collect()
}

pub struct LongReadsUniqueEdgeAnalyzer<'g> {
    graph: &'g PathGraph,
    filter_threshold: f64,
    prior_threshold: f64,
    unique_edges: BTreeSet<EdgeId>,
    max_repeat_length: usize,
    uneven_depth: bool,
}

impl<'g> LongReadsUniqueEdgeAnalyzer<'g> {
    pub fn new(
        graph: &'g PathGraph,
        coverage: &GraphCoverageMap,
        filter_threshold: f64,
        prior_threshold: f64,
        max_repeat_length: usize,
        uneven_depth: bool,
    ) -> Self {
        let mut analyzer = Self {
            graph,
            filter_threshold,
            prior_threshold,
            unique_edges: BTreeSet::new(),
            max_repeat_length,
            uneven_depth,
        };
        analyzer.find_all_unique_edges(coverage);
        analyzer
    }

    pub fn is_unique(&self, edge: EdgeId) -> bool {
        self.unique_edges.contains(&edge)
    }

    fn unique_edge(&self, edge: EdgeId, coverage: &GraphCoverageMap) -> bool {
        if self.graph.edge_length(edge) > self.max_repeat_length {
            return true;
        }
        if coverage.size() == 0 {
            return false;
        }
        let paths = paths_covering(coverage, edge);
        let mut positions = Vec::with_capacity(paths.len());
        for path in &paths {
            let position = path.find_all(edge, 0);
            let [position] = position.as_slice() else {
                return false;
            };
            positions.push(*position);
        }
        for (i, first) in paths.iter().enumerate() {
            for (j, second) in paths.iter().enumerate().skip(i) {
                let (pos1, pos2) = (positions[i], positions[j]);
                if !self.consistent_path(first, pos1, second, pos2)
                    && self.check_inconsistence(first, pos1, second, pos2, &paths)
                {
                    return false;
                }
            }
        }
        true
    }

    fn consistent_path(
        &self,
        first: &BidirectionalPath,
        pos1: usize,
        second: &BidirectionalPath,
        pos2: usize,
    ) -> bool {
        equal_begins(self.graph, first, pos1, second, pos2, false)
            && equal_ends(self.graph, first, pos1, second, pos2, false)
    }

    fn significantly_diff_weights(&self, first: f64, second: f64) -> bool {
        if first > self.filter_threshold && second > self.filter_threshold {
            first > second * self.prior_threshold || second > first * self.prior_threshold
        } else {
            true
        }
    }

    fn check_inconsistence(
        &self,
        first: &BidirectionalPath,
        pos1: usize,
        second: &BidirectionalPath,
        pos2: usize,
        paths: &[BidirectionalPath],
    ) -> bool {
        let graph = self.graph;
        let first_difference = first_not_equal_position(graph, first, pos1, second, pos2, false);
        let second_difference = first_not_equal_position(graph, second, pos2, first, pos1, false);
        if first_difference != usize::MAX && second_difference != usize::MAX {
            let cand1 = first.sub_path(graph, first_difference, pos1 + 1);
            let cand2 = second.sub_path(graph, second_difference, pos2 + 1);
            let (w1, w2) = Self::get_sub_paths_weights(&cand1, &cand2, paths);
            if !self.significantly_diff_weights(w1, w2) {
                return true;
            }
        }

        let first_difference = last_not_equal_position(graph, first, pos1, second, pos2, false);
        let second_difference = last_not_equal_position(graph, second, pos2, first, pos1, false);
        if first_difference != usize::MAX && second_difference != usize::MAX {
            let cand1 = first.sub_path(graph, pos1, first_difference + 1);
            let cand2 = second.sub_path(graph, pos2, second_difference + 1);
            let (w1, w2) = Self::get_sub_paths_weights(&cand1, &cand2, paths);
            if !self.significantly_diff_weights(w1, w2) {
                return true;
            }
        }
        false
    }

    fn get_sub_paths_weights(
        first: &BidirectionalPath,
        second: &BidirectionalPath,
        paths: &[BidirectionalPath],
    ) -> (f64, f64) {
        let mut w1 = 0.0;
        let mut w2 = 0.0;
        for path in paths {
            if Self::contains_sub_path(path, first) {
                w1 += path.get_weight();
            } else if Self::contains_sub_path(path, second) {
                w2 += path.get_weight();
            }
        }
        (w1, w2)
    }

    fn contains_sub_path(path: &BidirectionalPath, sub_path: &BidirectionalPath) -> bool {
        (0..path.size()).any(|i| path.compare_from(i, sub_path))
    }

    fn find_all_unique_coverage_edges(&mut self) {
        assert!(!self.uneven_depth);
        let graph = self.graph;
        let mut total_length = 0usize;
        let mut long_length = 0usize;
        let mut long_coverage = 0.0;
        for edge in graph.edges() {
            let length = graph.edge_length(edge);
            total_length = total_length.wrapping_add(length);
            if length >= self.max_repeat_length {
                long_coverage += CoverageIndex.coverage(graph, edge) * length as f64;
                long_length = long_length.wrapping_add(length);
            }
        }
        if long_length.wrapping_mul(4) < total_length {
            return;
        }

        long_coverage /= long_length as f64;
        for edge in graph.edges() {
            if graph.edge_length(edge) > 500
                && CoverageIndex.coverage(graph, edge) < 1.2 * long_coverage
            {
                self.unique_edges.insert(edge);
                self.unique_edges.insert(graph.conjugate_edge(edge));
            }
        }
    }

    fn find_all_unique_edges(&mut self, coverage: &GraphCoverageMap) {
        for edge in self.graph.edges() {
            if self.unique_edge(edge, coverage) {
                self.unique_edges.insert(edge);
                self.unique_edges.insert(self.graph.conjugate_edge(edge));
            }
        }
        if !self.uneven_depth {
            self.find_all_unique_coverage_edges();
        }
    }
}

fn collect_long_read_candidates(
    graph: &PathGraph,
    coverage: &GraphCoverageMap,
    path: &BidirectionalPath,
    candidates: &[EdgeWithDistance],
    unique_back_path: impl Fn(&BidirectionalPath, usize) -> bool,
) -> (BTreeMap<EdgeId, f64>, BTreeSet<EdgeId>) {
    let mut weights = candidates
        .iter()
        .map(|edge| (edge.edge, 0.0))
        .collect::<BTreeMap<_, _>>();
    let mut supported = BTreeSet::new();
    if path.is_empty() {
        return (weights, supported);
    }

    let last = path.back();
    for supporting in paths_covering(coverage, last) {
        for position in supporting.find_all(last, 0) {
            if position + 1 < supporting.size()
                && equal_begins(graph, path, path.size() - 1, &supporting, position, false)
                && unique_back_path(&supporting, position)
            {
                let edge = supporting.at(position + 1);
                *weights.entry(edge).or_default() += supporting.get_weight();
                supported.insert(edge);
            }
        }
    }
    (weights, supported)
}

fn filter_ranked_candidates<K: Clone + Ord>(
    supported: &mut BTreeSet<K>,
    weights: BTreeMap<K, f64>,
    filtering_threshold: f64,
    priority: Option<f64>,
) {
    let mut weights: Vec<_> = weights.into_iter().collect();
    weights.sort_by(edge_with_weight_compare_reverse);
    let Some((best, weight)) = weights.first() else {
        supported.clear();
        return;
    };
    if *weight < filtering_threshold {
        supported.clear();
        return;
    }
    if let Some(priority) = priority
        && let Some((_, runner_up)) = weights.get(1)
    {
        if *weight > priority * runner_up {
            supported.clear();
            supported.insert(best.clone());
        } else {
            for (candidate, candidate_weight) in &weights {
                if candidate_weight * priority < *weight {
                    supported.remove(candidate);
                }
            }
        }
    }
}

pub struct LongReadsRnaExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    coverage: Arc<GraphCoverageMap>,
    filtering_threshold: f64,
    min_significant_overlap: usize,
}

impl<'a> LongReadsRnaExtensionChooser<'a> {
    pub fn new(
        graph: &'a PathGraph,
        coverage: Arc<GraphCoverageMap>,
        filtering_threshold: f64,
        min_significant_overlap: usize,
    ) -> Self {
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
            coverage,
            filtering_threshold,
            min_significant_overlap,
        }
    }

    fn unique_back_path(&self, path: &BidirectionalPath, position: usize) -> bool {
        (0..=position)
            .rev()
            .any(|i| self.base.graph.edge_length(path.at(i)) >= self.min_significant_overlap)
    }
}

impl<'a> ExtensionChooser<'a> for LongReadsRnaExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        if edges.is_empty() {
            return Vec::new();
        }
        let (weights, mut supported) = collect_long_read_candidates(
            self.base.graph,
            &self.coverage,
            path,
            edges,
            |path, position| self.unique_back_path(path, position),
        );
        filter_ranked_candidates(&mut supported, weights, self.filtering_threshold, None);
        edges
            .iter()
            .filter(|edge| supported.contains(&edge.edge))
            .cloned()
            .collect()
    }
}

pub struct LongReadsExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    coverage: Arc<GraphCoverageMap>,
    filtering_threshold: f64,
    weight_priority_threshold: f64,
    min_significant_overlap: usize,
    unique_edge_analyzer: LongReadsUniqueEdgeAnalyzer<'a>,
}

impl<'a> LongReadsExtensionChooser<'a> {
    pub fn new(
        graph: &'a PathGraph,
        coverage: Arc<GraphCoverageMap>,
        filtering_threshold: f64,
        weight_priority_threshold: f64,
        unique_edge_priority_threshold: f64,
        min_significant_overlap: usize,
        max_repeat_length: usize,
        uneven_depth: bool,
    ) -> Self {
        let unique_edge_analyzer = LongReadsUniqueEdgeAnalyzer::new(
            graph,
            &coverage,
            filtering_threshold,
            unique_edge_priority_threshold,
            max_repeat_length,
            uneven_depth,
        );
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
            coverage,
            filtering_threshold,
            weight_priority_threshold,
            min_significant_overlap,
            unique_edge_analyzer,
        }
    }

    fn unique_back_path(&self, path: &BidirectionalPath, position: usize) -> bool {
        (0..=position).rev().any(|i| {
            let edge = path.at(i);
            self.unique_edge_analyzer.is_unique(edge)
                && self.base.graph.edge_length(edge) >= self.min_significant_overlap
        })
    }
}

impl<'a> ExtensionChooser<'a> for LongReadsExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        if edges.is_empty() {
            return Vec::new();
        }
        let (weights, mut supported) = collect_long_read_candidates(
            self.base.graph,
            &self.coverage,
            path,
            edges,
            |path, position| self.unique_back_path(path, position),
        );
        filter_ranked_candidates(
            &mut supported,
            weights,
            self.filtering_threshold,
            Some(self.weight_priority_threshold),
        );
        edges
            .iter()
            .filter(|edge| supported.contains(&edge.edge))
            .cloned()
            .collect()
    }
}

pub struct TrustedContigsExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    coverage: Arc<GraphCoverageMap>,
    filtering_threshold: f64,
    weight_priority_threshold: f64,
    min_significant_overlap: usize,
    unique_edge_analyzer: LongReadsUniqueEdgeAnalyzer<'a>,
    use_low_quality_matching: bool,
}

impl<'a> TrustedContigsExtensionChooser<'a> {
    pub fn new(
        graph: &'a PathGraph,
        coverage: Arc<GraphCoverageMap>,
        filtering_threshold: f64,
        weight_priority_threshold: f64,
        unique_edge_priority_threshold: f64,
        min_significant_overlap: usize,
        max_repeat_length: usize,
        uneven_depth: bool,
        use_low_quality_matching: bool,
    ) -> Self {
        let unique_edge_analyzer = LongReadsUniqueEdgeAnalyzer::new(
            graph,
            &coverage,
            filtering_threshold,
            unique_edge_priority_threshold,
            max_repeat_length,
            uneven_depth,
        );
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
            coverage,
            filtering_threshold,
            weight_priority_threshold,
            min_significant_overlap,
            unique_edge_analyzer,
            use_low_quality_matching,
        }
    }

    fn get_candidates(
        &self,
        path: &BidirectionalPath,
        weights: &mut BTreeMap<EdgeWithDistance, f64>,
        start: usize,
        comparator: impl Fn(&BidirectionalPath, usize) -> (bool, usize),
    ) -> (bool, BTreeSet<EdgeWithDistance>) {
        let edge = path.at(start);
        let reads = paths_covering(&self.coverage, edge);
        let mut candidates = BTreeSet::new();
        for supporting in &reads {
            for position in supporting.find_all(edge, 0) {
                if position + 1 >= supporting.size() {
                    continue;
                }
                let (good, matched) = comparator(supporting, position);
                if good {
                    let gap = supporting.gap_at(position + 1);
                    let next =
                        EdgeWithDistance::new(supporting.at(position + 1), gap.gap, gap.gap_seq);
                    *weights.entry(next.clone()).or_default() +=
                        matched as f64 * supporting.get_weight();
                    candidates.insert(next);
                }
            }
        }
        (!reads.is_empty(), candidates)
    }

    fn get_high_quality_candidates(
        &self,
        path: &BidirectionalPath,
        weights: &mut BTreeMap<EdgeWithDistance, f64>,
    ) -> BTreeSet<EdgeWithDistance> {
        let start = path.size() - 1;
        let comparator = |supporting: &BidirectionalPath, position| {
            let good = equal_begins(self.base.graph, path, start, supporting, position, false);
            let matched = start + 1;
            let privilege = if self.has_unique_edge(path, 0, matched) {
                3
            } else {
                1
            };
            (good, matched * privilege)
        };
        self.get_candidates(path, weights, start, comparator).1
    }

    fn get_low_quality_candidates(
        &self,
        path: &BidirectionalPath,
        weights: &mut BTreeMap<EdgeWithDistance, f64>,
    ) -> BTreeSet<EdgeWithDistance> {
        for i in 0..path.size().min(2) {
            let start = path.size() - 1 - i;
            let used_unique_edge = self.is_unique_edge(path.at(start));
            let (reads_found, candidates) =
                self.get_candidates(path, weights, start, |supporting, position| {
                    // In the source the skipped-edge counter makes the first
                    // mismatch terminate this prefix comparison.
                    let mut matched = 0;
                    for (first, second) in (0..=start).rev().zip((0..=position).rev()) {
                        if path.at(first) != supporting.at(second) {
                            break;
                        }
                        matched += 1;
                    }
                    let from = position + 1 - matched;
                    (self.has_unique_edge(supporting, from, matched), matched)
                });
            if reads_found || !candidates.is_empty() {
                return candidates;
            }
            if used_unique_edge {
                break;
            }
        }
        BTreeSet::new()
    }

    fn is_unique_edge(&self, edge: EdgeId) -> bool {
        self.unique_edge_analyzer.is_unique(edge)
            && self.base.graph.edge_length(edge) >= self.min_significant_overlap
    }

    fn has_unique_edge(&self, path: &BidirectionalPath, from: usize, count: usize) -> bool {
        (from..from + count).any(|index| self.is_unique_edge(path.at(index)))
    }
}

impl<'a> ExtensionChooser<'a> for TrustedContigsExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, _: &[EdgeWithDistance]) -> EdgeContainer {
        if path.is_empty() {
            return Vec::new();
        }
        let mut weights = BTreeMap::new();
        let mut supported = self.get_high_quality_candidates(path, &mut weights);
        if self.use_low_quality_matching && supported.is_empty() {
            supported = self.get_low_quality_candidates(path, &mut weights);
        }
        filter_ranked_candidates(
            &mut supported,
            weights,
            self.filtering_threshold,
            Some(self.weight_priority_threshold),
        );
        supported.into_iter().collect()
    }
}

pub struct CoordinatedCoverageExtensionChooser<'a> {
    base: ExtensionChooserBase<'a>,
    provider: Arc<CoverageAwareIdealInfoProvider<'a>>,
    max_edge_length_in_repeat: usize,
    delta: f64,
    min_path_len: usize,
}

impl<'a> CoordinatedCoverageExtensionChooser<'a> {
    pub fn new(
        graph: &'a PathGraph,
        provider: Arc<CoverageAwareIdealInfoProvider<'a>>,
        max_edge_length_in_repeat: usize,
        delta: f64,
        min_path_len: usize,
    ) -> Self {
        Self {
            base: ExtensionChooserBase::new(graph, None, -1.0),
            provider,
            max_edge_length_in_repeat,
            delta,
            min_path_len,
        }
    }

    fn update_can_be_processed(
        &self,
        vertex: VertexId,
        queue: &mut VecDeque<VertexId>,
        coverage: f64,
    ) {
        let graph = self.base.graph;
        for edge in graph.outgoing_edges(vertex) {
            if graph.edge_length(edge) <= self.max_edge_length_in_repeat
                && self.compatible_edge(edge, coverage)
            {
                queue.push_back(graph.edge_end(edge));
            }
        }
    }

    fn get_repeat_component(
        &self,
        start: VertexId,
        coverage: f64,
    ) -> GraphComponent<'a, PathGraph> {
        let graph = self.base.graph;
        let mut vertices = BTreeSet::from([start]);
        let mut queue = VecDeque::new();
        self.update_can_be_processed(start, &mut queue, coverage);
        while let Some(vertex) = queue.pop_front() {
            if !vertices.insert(vertex) {
                return GraphComponent::empty(graph, "");
            }
            self.update_can_be_processed(vertex, &mut queue, coverage);
        }
        GraphComponent::from_vertices(graph, vertices, false, "")
    }

    fn final_filter(edges: &[EdgeWithDistance], extension: EdgeId) -> EdgeContainer {
        edges
            .iter()
            .filter(|edge| edge.edge == extension)
            .cloned()
            .collect()
    }

    fn compatible_edge(&self, edge: EdgeId, coverage: f64) -> bool {
        ge(
            CoverageIndex.coverage(self.base.graph, edge),
            coverage * self.delta,
        )
    }

    fn analyze_extension(&self, extension: EdgeId, coverage: f64) -> f64 {
        let graph = self.base.graph;
        let mut ahead_coverage = f64::MAX;
        if !self.compatible_edge(extension, coverage) {
            return ahead_coverage;
        }
        if graph.edge_length(extension) > self.max_edge_length_in_repeat {
            return CoverageIndex.coverage(graph, extension);
        }

        let component = self.get_repeat_component(graph.edge_end(extension), coverage);
        if component.v_size() == 0
            || component
                .edge_iter()
                .any(|edge| graph.edge_length(edge) > self.max_edge_length_in_repeat)
        {
            return -1.0;
        }

        for &vertex in component.exits() {
            for edge in graph.outgoing_edges(vertex) {
                let edge_coverage = CoverageIndex.coverage(graph, edge);
                if graph.edge_length(edge) > self.max_edge_length_in_repeat
                    && self.compatible_edge(edge, coverage)
                    && ls(edge_coverage, ahead_coverage)
                {
                    ahead_coverage = edge_coverage;
                }
            }
        }
        ahead_coverage
    }

    fn find_extension_through_repeat(
        &self,
        edges: &[EdgeWithDistance],
        coverage: f64,
    ) -> EdgeContainer {
        let mut good = BTreeMap::new();
        for edge in edges {
            let ahead = self.analyze_extension(edge.edge, coverage);
            if ahead == f64::MAX {
                continue;
            }
            if ls(ahead, 0.0) {
                return Vec::new();
            }
            good.insert(edge.edge, ahead);
        }

        if good.len() == 1 {
            let (&edge, &ahead) = good.first_key_value().expect("single extension candidate");
            if le(ahead, coverage / self.delta) {
                return Self::final_filter(edges, edge);
            }
        }
        Vec::new()
    }
}

impl<'a> ExtensionChooser<'a> for CoordinatedCoverageExtensionChooser<'a> {
    fn base(&self) -> &ExtensionChooserBase<'a> {
        &self.base
    }

    fn filter(&self, path: &BidirectionalPath, edges: &[EdgeWithDistance]) -> EdgeContainer {
        if edges.len() < 2 || path.length() < self.min_path_len || path.is_empty() {
            return Vec::new();
        }
        let coverage = self.provider.estimate_path_coverage(path);
        if eq(coverage, -1.0) || le(coverage, 10.0) {
            return Vec::new();
        }

        let graph = self.base.graph;
        if edges
            .iter()
            .any(|edge| path.contains_vertex(graph, graph.edge_end(edge.edge)))
        {
            return Vec::new();
        }
        self.find_extension_through_repeat(edges, coverage)
    }
}
