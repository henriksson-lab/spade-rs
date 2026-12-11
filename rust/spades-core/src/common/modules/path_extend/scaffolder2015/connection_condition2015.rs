// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, RwLock};

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::dijkstra::dijkstra_helper::create_bounded_dijkstra;
use crate::common::assembly_graph::graph_support::basic_edge_conditions::EdgeCondition;
use crate::common::assembly_graph::paths::bidirectional_path::{BidirectionalPath, PathGraph};
use crate::common::math::xmath::{ge, gr};

use super::super::paired_library::PairedLibrary;
use super::super::pe_utils::GraphCoverageMap;
use super::super::scaff_supplementary::ScaffoldingUniqueEdgeStorage;

pub type EdgeSet = BTreeSet<EdgeId>;
pub type Connections = BTreeMap<EdgeId, f64>;
pub type SharedConnectionCondition<'a> = Arc<dyn ConnectionCondition + 'a>;

pub struct LengthLowerBound {
    min_length: usize,
}

impl LengthLowerBound {
    pub fn new(_graph: &PathGraph, min_length: usize) -> Self {
        Self { min_length }
    }
}

impl EdgeCondition for LengthLowerBound {
    fn check(&self, graph: &PathGraph, edge: EdgeId) -> bool {
        graph.edge_length(edge) >= self.min_length
    }
}

pub trait ConnectionCondition: Send + Sync {
    fn connected_with(&self, edge: EdgeId) -> Connections;

    fn connected_with_unique(
        &self,
        edge: EdgeId,
        storage: &ScaffoldingUniqueEdgeStorage,
    ) -> Connections {
        let mut connections = self.connected_with(edge);
        connections.retain(|&edge, _| storage.is_unique(edge));
        connections
    }

    fn get_median_gap(&self, first: EdgeId, second: EdgeId) -> i32;

    fn get_lib_index(&self) -> usize;

    fn is_last(&self) -> bool {
        false
    }
}

pub struct PairedLibConnectionCondition<'a> {
    graph: &'a PathGraph,
    library: PairedLibrary<'a>,
    lib_index: usize,
    min_read_count: usize,
    pub left_dist_delta: i32,
    pub right_dist_delta: i32,
}

impl<'a> PairedLibConnectionCondition<'a> {
    pub fn new(
        graph: &'a PathGraph,
        library: PairedLibrary<'a>,
        lib_index: usize,
        min_read_count: usize,
    ) -> Self {
        let left_dist_delta = library.get_is_max() as i32;
        let right_dist_delta = (library.get_is_var() as i32)
            .wrapping_mul(5)
            .max(left_dist_delta);
        Self {
            graph,
            library,
            lib_index,
            min_read_count,
            left_dist_delta,
            right_dist_delta,
        }
    }

    pub fn get_weight(&self, first: EdgeId, second: EdgeId) -> f64 {
        let (min, max) = self.distance_interval(first);
        self.library
            .count_paired_info_in_range(first, second, min, max)
    }

    fn distance_interval(&self, edge: EdgeId) -> (i32, i32) {
        let length = self.graph.edge_length(edge) as i32;
        (
            length.wrapping_sub(self.left_dist_delta),
            length.wrapping_add(self.right_dist_delta),
        )
    }

    fn jumping_edges(&self, edge: EdgeId) -> EdgeSet {
        let mut result = BTreeSet::new();
        let (min, max) = self.distance_interval(edge);
        self.library.find_jump_edges(edge, &mut result, min, max, 0);
        result
    }
}

impl ConnectionCondition for PairedLibConnectionCondition<'_> {
    fn get_lib_index(&self) -> usize {
        self.lib_index
    }

    fn connected_with(&self, edge: EdgeId) -> Connections {
        let conjugate = self.graph.conjugate_edge(edge);
        self.jumping_edges(edge)
            .into_iter()
            .filter_map(|other| {
                let weight = self.get_weight(edge, other);
                (other != edge && other != conjugate && ge(weight, self.min_read_count as f64))
                    .then_some((other, weight))
            })
            .collect()
    }

    fn get_median_gap(&self, first: EdgeId, second: EdgeId) -> i32 {
        let mut distances = Vec::new();
        let mut weights = Vec::new();
        self.library
            .count_distances(first, second, &mut distances, &mut weights);
        let (min, max) = self.distance_interval(first);
        let mut histogram = vec![(0, 0.0); distances.len()];
        histogram.extend(
            distances
                .into_iter()
                .zip(weights)
                .filter(|&(distance, _)| (min..=max).contains(&distance)),
        );

        strict_weighted_median(&mut histogram).map_or(0, |median| {
            median.wrapping_sub(self.graph.edge_length(first) as i32)
        })
    }
}

pub struct LongReadsLibConnectionCondition {
    lib_index: usize,
    min_read_count: usize,
    coverage: Arc<GraphCoverageMap>,
}

impl LongReadsLibConnectionCondition {
    pub fn new(
        _graph: &PathGraph,
        lib_index: usize,
        min_read_count: usize,
        coverage: Arc<GraphCoverageMap>,
    ) -> Self {
        Self {
            lib_index,
            min_read_count,
            coverage,
        }
    }

    fn covering_paths(&self, edge: EdgeId) -> impl Iterator<Item = BidirectionalPath> {
        self.coverage
            .get_covering_paths(edge)
            .into_iter()
            .filter_map(|path| path.upgrade())
    }

    fn check_path(
        path: &BidirectionalPath,
        first: EdgeId,
        second: EdgeId,
    ) -> Option<(usize, usize)> {
        let first = path.find_all(first, 0);
        let second = path.find_all(second, 0);
        match (first.as_slice(), second.as_slice()) {
            ([first], [second]) if *first + 1 < path.size() => Some((*first, *second)),
            _ => None,
        }
    }
}

impl ConnectionCondition for LongReadsLibConnectionCondition {
    fn get_lib_index(&self) -> usize {
        self.lib_index
    }

    fn connected_with(&self, _: EdgeId) -> Connections {
        Connections::new()
    }

    fn connected_with_unique(
        &self,
        edge: EdgeId,
        storage: &ScaffoldingUniqueEdgeStorage,
    ) -> Connections {
        let mut weights = Connections::new();
        for path in self.covering_paths(edge) {
            let positions = path.find_all(edge, 0);
            let [position] = positions.as_slice() else {
                continue;
            };
            if let Some(next) = (*position + 1..path.size())
                .map(|index| path.at(index))
                .find(|&edge| storage.is_unique(edge))
                && Self::check_path(&path, edge, next).is_some()
            {
                *weights.entry(next).or_default() += path.get_weight();
            }
        }
        weights.retain(|_, weight| *weight as usize >= self.min_read_count);
        weights
    }

    fn get_median_gap(&self, first: EdgeId, second: EdgeId) -> i32 {
        let mut histogram: Vec<_> = self
            .covering_paths(first)
            .filter_map(|path| {
                let (pos1, pos2) = Self::check_path(&path, first, second)?;
                let gap = path.length_at(pos1 + 1).wrapping_sub(path.length_at(pos2)) as i32;
                Some((gap, path.get_weight()))
            })
            .collect();
        strict_weighted_median(&mut histogram).unwrap_or_default()
    }
}

pub struct ScaffoldGraphPairedConnectionCondition<'a> {
    base: PairedLibConnectionCondition<'a>,
    graph_edges: &'a EdgeSet,
    always_add: usize,
    never_add: usize,
    relative_threshold: f64,
}

impl<'a> ScaffoldGraphPairedConnectionCondition<'a> {
    pub fn new(
        graph: &'a PathGraph,
        graph_edges: &'a EdgeSet,
        library: PairedLibrary<'a>,
        lib_index: usize,
        always_add: usize,
        never_add: usize,
        relative_threshold: f64,
    ) -> Self {
        Self {
            base: PairedLibConnectionCondition::new(graph, library, lib_index, never_add),
            graph_edges,
            always_add,
            never_add,
            relative_threshold,
        }
    }
}

impl ConnectionCondition for ScaffoldGraphPairedConnectionCondition<'_> {
    fn get_lib_index(&self) -> usize {
        self.base.get_lib_index()
    }

    fn get_median_gap(&self, first: EdgeId, second: EdgeId) -> i32 {
        self.base.get_median_gap(first, second)
    }

    fn connected_with(&self, edge: EdgeId) -> Connections {
        let candidates = self.base.jumping_edges(edge);
        let conjugate = self.base.graph.conjugate_edge(edge);
        let eligible = |candidate| candidate != edge && candidate != conjugate;
        let mut max_weight = 0.0;
        for &candidate in &candidates {
            if eligible(candidate) {
                let weight = self.base.get_weight(edge, candidate);
                if self.graph_edges.contains(&candidate) && gr(weight, max_weight) {
                    max_weight = weight;
                }
            }
        }
        let threshold = (self.never_add as f64)
            .max((self.always_add as f64).min(max_weight * self.relative_threshold));
        candidates
            .into_iter()
            .filter_map(|candidate| {
                let weight = self.base.get_weight(edge, candidate);
                (eligible(candidate) && ge(weight, threshold)).then_some((candidate, weight))
            })
            .collect()
    }
}

pub struct AssemblyGraphConnectionCondition<'a> {
    graph: &'a PathGraph,
    max_connection_length: usize,
    interesting_edges: EdgeSet,
    stored_distances: RwLock<BTreeMap<EdgeId, Connections>>,
}

impl<'a> AssemblyGraphConnectionCondition<'a> {
    pub fn new(
        graph: &'a PathGraph,
        max_connection_length: usize,
        unique_edges: &ScaffoldingUniqueEdgeStorage,
    ) -> Self {
        Self {
            graph,
            max_connection_length,
            interesting_edges: unique_edges.unique_edges().clone(),
            stored_distances: RwLock::default(),
        }
    }

    pub fn add_interesting_edges(&mut self, edge_condition: impl Fn(EdgeId) -> bool) {
        self.interesting_edges
            .extend(self.graph.edges().filter(|&edge| edge_condition(edge)));
        self.stored_distances
            .get_mut()
            .expect("assembly graph connectivity cache")
            .clear();
    }
}

impl ConnectionCondition for AssemblyGraphConnectionCondition<'_> {
    fn connected_with(&self, edge: EdgeId) -> Connections {
        assert!(
            self.interesting_edges.contains(&edge),
            "edge not applicable for connection condition"
        );
        if let Some(connection) = self
            .stored_distances
            .read()
            .expect("assembly graph connectivity cache")
            .get(&edge)
        {
            return connection.clone();
        }
        let graph = self.graph;
        let end = graph.edge_end(edge);
        let mut connections: Connections = graph
            .outgoing_edges(end)
            .filter(|edge| self.interesting_edges.contains(edge))
            .map(|edge| (edge, 1.0))
            .collect();
        let mut dijkstra = create_bounded_dijkstra(graph, self.max_connection_length, usize::MAX);
        dijkstra.run(end);
        for (vertex, distance) in dijkstra.reached() {
            if distance < self.max_connection_length {
                connections.extend(
                    graph
                        .outgoing_edges(vertex)
                        .filter(|edge| self.interesting_edges.contains(edge))
                        .map(|edge| (edge, 1.0)),
                );
            }
        }
        self.stored_distances
            .write()
            .expect("assembly graph connectivity cache")
            .entry(edge)
            .or_insert(connections)
            .clone()
    }

    fn get_lib_index(&self) -> usize {
        usize::MAX
    }

    fn get_median_gap(&self, _: EdgeId, _: EdgeId) -> i32 {
        0
    }

    fn is_last(&self) -> bool {
        true
    }
}

fn strict_weighted_median(histogram: &mut [(i32, f64)]) -> Option<i32> {
    histogram.sort_by(|first, second| {
        first
            .0
            .cmp(&second.0)
            .then_with(|| first.1.partial_cmp(&second.1).unwrap_or(Ordering::Equal))
    });
    let total = histogram.iter().map(|(_, weight)| weight).sum::<f64>();
    let mut cumulative = 0.0;
    for &(value, weight) in histogram.iter() {
        cumulative += weight;
        if cumulative * 2.0 > total {
            return Some(value);
        }
    }
    None
}
