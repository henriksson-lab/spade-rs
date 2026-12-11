// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::sync::{Arc, Mutex};

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    dijkstra::dijkstra_helper::create_bounded_dijkstra,
    paths::{
        bidirectional_path::{BidirectionalPath, Gap, PathGraph},
        bidirectional_path_container::{BidirectionalPathMap, PathContainer},
    },
};
use crate::common::configs::pe_config_struct::LongReads;
use crate::common::math::xmath;
use crate::common::pipeline::graph_pack::GraphPack;

use super::pe_utils::GraphCoverageMap;

#[derive(Default)]
pub struct ScaffoldingUniqueEdgeStorage {
    unique_edges: BTreeSet<EdgeId>,
    min_unique_length: usize,
}

impl ScaffoldingUniqueEdgeStorage {
    pub fn is_unique(&self, edge: EdgeId) -> bool {
        self.unique_edges.contains(&edge)
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = EdgeId> + DoubleEndedIterator + '_ {
        self.unique_edges.iter().copied()
    }

    pub fn erase(&mut self, edge: EdgeId) -> bool {
        self.unique_edges.remove(&edge)
    }

    pub fn size(&self) -> usize {
        self.unique_edges.len()
    }

    pub fn is_empty(&self) -> bool {
        self.unique_edges.is_empty()
    }

    pub fn min_length(&self) -> usize {
        self.min_unique_length
    }

    pub fn set_min_length(&mut self, min_length: usize) {
        self.min_unique_length = min_length;
    }

    pub fn unique_edges(&self) -> &BTreeSet<EdgeId> {
        &self.unique_edges
    }
}

pub struct ScaffoldingUniqueEdgeAnalyzer<'a> {
    pack: &'a GraphPack,
    graph: &'a Graph,
    length_cutoff: usize,
    median_coverage: Option<f64>,
    relative_coverage_variation: f64,
}

impl<'a> ScaffoldingUniqueEdgeAnalyzer<'a> {
    const MAX_DIFFERENT_EDGES: usize = 20;
    const MAX_DIJKSTRA_DEPTH: usize = 1000;
    const MAX_DIJKSTRA_VERTICES: usize = 1000;
    const OVERWHELMING_MAJORITY: usize = 10;

    pub fn new(
        pack: &'a GraphPack,
        apriori_length_cutoff: usize,
        max_relative_coverage: f64,
    ) -> Self {
        let mut analyzer = Self {
            pack,
            graph: &pack.graph,
            length_cutoff: apriori_length_cutoff,
            median_coverage: None,
            relative_coverage_variation: max_relative_coverage,
        };
        analyzer.set_coverage_based_cutoff();
        analyzer
    }

    fn set_coverage_based_cutoff(&mut self) {
        let mut coverages = Vec::new();
        let mut total_len = 0;
        for edge in self.graph.edges() {
            let length = self.graph.edge_length(edge);
            if length > self.length_cutoff {
                coverages.push((self.graph.coverage(edge), length));
                total_len += length;
            }
        }
        if total_len == 0 {
            return;
        }
        coverages.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
        let mut current_len = 0;
        let mut i = 0;
        while current_len < total_len / 2 && i < coverages.len() {
            current_len += coverages[i].1;
            i += 1;
        }
        self.median_coverage = Some(coverages[i.min(coverages.len() - 1)].0);
    }

    pub fn fill_unique_edge_storage(&self, storage: &mut ScaffoldingUniqueEdgeStorage) {
        storage.unique_edges.clear();
        storage.set_min_length(self.length_cutoff);
        let Some(median) = self.median_coverage else {
            return;
        };
        let lower = median * (1.0 - self.relative_coverage_variation);
        let upper = median * (1.0 + self.relative_coverage_variation);
        for edge in self.graph.edges() {
            let coverage = self.graph.coverage(edge);
            if self.conservative_by_length(edge) && coverage > lower && coverage < upper {
                storage.unique_edges.insert(edge);
            }
        }
    }

    fn conservative_by_length(&self, edge: EdgeId) -> bool {
        self.graph.edge_length(edge) >= self.length_cutoff
    }

    fn fill_next_edge_voting(
        &self,
        active_paths: &mut BidirectionalPathMap<usize>,
        direction: i32,
    ) -> BTreeMap<EdgeId, usize> {
        let mut votes = BTreeMap::new();
        for (key, position) in active_paths {
            let Some(path) = key.upgrade() else {
                *position = usize::MAX;
                continue;
            };
            let size = path.size();
            let mut cursor = *position as i32 + direction;
            *position = size;
            while cursor >= 0 && (cursor as usize) < size {
                let edge = path.at(cursor as usize);
                if self.conservative_by_length(edge) {
                    *votes.entry(edge).or_default() += path.get_weight().round() as usize;
                    *position = cursor as usize;
                    break;
                }
                cursor += direction;
            }
        }
        votes
    }

    fn conservative_by_paths_in_direction(
        &self,
        edge: EdgeId,
        coverage: &GraphCoverageMap,
        config: &LongReads,
        direction: i32,
    ) -> bool {
        let mut active_paths = BidirectionalPathMap::new();
        let mut loop_weight = 0;
        let mut nonloop_weight = 0;
        for key in coverage.get_covering_paths(edge) {
            let Some(path) = key.upgrade() else { continue };
            let positions = path.find_all(edge, 0);
            let weight = path.get_weight().round() as usize;
            if positions.len() > 1 {
                loop_weight += weight;
            } else if let Some(&position) = positions.first() {
                if path.size() > 1 {
                    nonloop_weight += weight;
                }
                active_paths.insert(key, position);
            }
        }
        if loop_weight > 2 && loop_weight * Self::OVERWHELMING_MAJORITY > nonloop_weight {
            return false;
        }

        let mut previous = edge;
        while !active_paths.is_empty() {
            let votes = self.fill_next_edge_voting(&mut active_paths, direction);
            if votes.is_empty() {
                break;
            }
            let mut next = previous;
            let mut most_votes = 0;
            for (&candidate, &votes) in &votes {
                if votes > most_votes {
                    next = candidate;
                    most_votes = votes;
                }
            }
            let alternatives: usize = votes
                .into_iter()
                .filter_map(|(candidate, votes)| (candidate != next && votes > 2).then_some(votes))
                .sum();
            if xmath::ls(
                most_votes as f64,
                config.unique_edge_priority * alternatives as f64,
            ) {
                return false;
            }
            active_paths.retain(|key, position| {
                key.upgrade()
                    .is_some_and(|path| *position < path.size() && path.at(*position) == next)
            });
            previous = next;
        }
        true
    }

    fn conservative_by_paths(
        &self,
        edge: EdgeId,
        coverage: &GraphCoverageMap,
        config: &LongReads,
    ) -> bool {
        self.conservative_by_paths_in_direction(edge, coverage, config, 1)
            && self.conservative_by_paths_in_direction(edge, coverage, config, -1)
    }

    fn check_correctness(&self, storage: &ScaffoldingUniqueEdgeStorage) {
        for edge in self.graph.edges() {
            assert_eq!(
                storage.is_unique(edge),
                storage.is_unique(self.graph.conjugate_edge(edge)),
                "uniqueness differs between conjugates of edge {edge}"
            );
        }
    }

    fn get_children<'c>(
        &self,
        vertex: VertexId,
        cache: &'c mut BTreeMap<VertexId, BTreeSet<VertexId>>,
    ) -> &'c BTreeSet<VertexId> {
        cache.entry(vertex).or_insert_with(|| {
            let mut dijkstra = create_bounded_dijkstra(
                self.graph,
                Self::MAX_DIJKSTRA_DEPTH,
                Self::MAX_DIJKSTRA_VERTICES,
            );
            dijkstra.run(vertex);
            std::iter::once(vertex)
                .chain(dijkstra.reached().map(|(vertex, _)| vertex))
                .collect()
        })
    }

    fn find_common_children_of_edges(
        &self,
        first: EdgeId,
        second: EdgeId,
        cache: &mut BTreeMap<VertexId, BTreeSet<VertexId>>,
    ) -> bool {
        let first_end = self.graph.edge_end(first);
        let second_end = self.graph.edge_end(second);
        self.get_children(first_end, cache);
        self.get_children(second_end, cache);
        let first_children = &cache[&first_end];
        let second_children = &cache[&second_end];
        first_children.contains(&self.graph.edge_start(second))
            || second_children.contains(&self.graph.edge_start(first))
            || !first_children.is_disjoint(second_children)
    }

    fn find_common_children_by_weight(&self, next_weights: &[(EdgeId, f64)]) -> bool {
        let mut cache = BTreeMap::new();
        let majority = Self::OVERWHELMING_MAJORITY as f64;
        for (i, &(first, first_weight)) in next_weights.iter().enumerate() {
            for &(second, second_weight) in &next_weights[i + 1..] {
                if first_weight * majority > second_weight
                    && second_weight * majority > first_weight
                    && !self.find_common_children_of_edges(first, second, &mut cache)
                {
                    return false;
                }
            }
        }
        true
    }

    fn find_common_children(&self, from: EdgeId, lib_index: usize) -> bool {
        let mut next_weights = Vec::new();
        let conjugate = self.graph.conjugate_edge(from);
        for (edge, histogram) in self.pack.clustered_indices[lib_index].get_edge(self.graph, from) {
            if edge == from || edge == conjugate {
                continue;
            }
            let weight: f64 = histogram
                .into_iter()
                .map(|point| f64::from(point.weight))
                .sum();
            if xmath::gr(weight, 1.0) {
                next_weights.push((edge, weight));
            }
        }
        next_weights.sort_unstable_by(|a, b| {
            if xmath::gr(a.1, b.1) {
                Ordering::Less
            } else if xmath::gr(b.1, a.1) {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        });
        next_weights.truncate(Self::MAX_DIFFERENT_EDGES);
        self.find_common_children_by_weight(&next_weights)
    }

    pub fn clear_long_edges_with_paired_lib(
        &self,
        lib_index: usize,
        storage: &mut ScaffoldingUniqueEdgeStorage,
    ) {
        let mut remove = BTreeSet::new();
        for edge in storage.iter() {
            if !self.find_common_children(edge, lib_index) {
                remove.insert(edge);
                remove.insert(self.graph.conjugate_edge(edge));
            }
        }
        storage.unique_edges.retain(|edge| !remove.contains(edge));
    }

    pub fn fill_unique_edges_with_long_reads(
        &self,
        coverage: &GraphCoverageMap,
        storage: &mut ScaffoldingUniqueEdgeStorage,
        config: &LongReads,
    ) {
        for edge in self.graph.edges() {
            if self.conservative_by_length(edge)
                && self.conservative_by_paths(edge, coverage, config)
            {
                storage.unique_edges.insert(edge);
            }
        }
        self.check_correctness(storage);
    }
}

#[derive(Default)]
struct UsedEdges {
    used: HashSet<EdgeId>,
    used_by_paths: HashMap<u64, HashSet<EdgeId>>,
}

impl UsedEdges {
    fn insert_pair(&mut self, edge: EdgeId, conjugate: EdgeId, path_id: u64) {
        self.used.extend([edge, conjugate]);
        self.used_by_paths
            .entry(path_id)
            .or_default()
            .extend([edge, conjugate]);
    }

    fn is_used_by_path(&self, edge: EdgeId, path_id: u64) -> bool {
        self.used_by_paths
            .get(&path_id)
            .is_some_and(|edges| edges.contains(&edge))
    }
}

pub struct UsedUniqueStorage<'a> {
    edges: Mutex<UsedEdges>,
    unique: &'a ScaffoldingUniqueEdgeStorage,
    graph: &'a PathGraph,
}

impl<'a> UsedUniqueStorage<'a> {
    pub fn new(unique: &'a ScaffoldingUniqueEdgeStorage, graph: &'a PathGraph) -> Self {
        Self {
            edges: Mutex::new(UsedEdges::default()),
            unique,
            graph,
        }
    }

    pub fn insert(&self, edge: EdgeId, path_id: u64) {
        if self.unique.is_unique(edge) {
            self.edges
                .lock()
                .expect("used unique edges lock poisoned")
                .insert_pair(edge, self.graph.conjugate_edge(edge), path_id);
        }
    }

    pub fn is_used_by_path(&self, edge: EdgeId, path_id: u64) -> bool {
        self.edges
            .lock()
            .expect("used unique edges lock poisoned")
            .is_used_by_path(edge, path_id)
    }

    pub fn is_used(&self, edge: EdgeId) -> bool {
        self.edges
            .lock()
            .expect("used unique edges lock poisoned")
            .used
            .contains(&edge)
    }

    pub fn is_used_and_unique_by_path(&self, edge: EdgeId, path_id: u64) -> bool {
        self.unique.is_unique(edge) && self.is_used_by_path(edge, path_id)
    }

    pub fn is_used_and_unique(&self, edge: EdgeId) -> bool {
        self.unique.is_unique(edge) && self.is_used(edge)
    }

    pub fn unique_check_enabled(&self) -> bool {
        !self.unique.is_empty()
    }

    pub fn try_use_edge(&self, path: &BidirectionalPath, edge: EdgeId, gap: Gap) -> bool {
        if self.unique.is_unique(edge) {
            let mut edges = self.edges.lock().expect("used unique edges lock poisoned");
            let path_id = path.get_id();
            if edges.used.contains(&edge) {
                if edges.is_used_by_path(edge, path_id) {
                    path.set_cycle_overlapping(path.find_first(edge));
                }
                return false;
            }
            edges.insert_pair(edge, self.graph.conjugate_edge(edge), path_id);
        }
        path.push_back(self.graph, edge, gap);
        true
    }
}

#[derive(Default)]
pub struct UniqueData {
    pub min_unique_length: usize,
    pub unique_variation: f64,
    pub main_unique_storage: ScaffoldingUniqueEdgeStorage,
    pub unique_storages: Vec<ScaffoldingUniqueEdgeStorage>,
    pub unique_pb_storage: ScaffoldingUniqueEdgeStorage,
    pub long_reads_paths: Vec<PathContainer>,
    pub long_reads_cov_map: Vec<Arc<GraphCoverageMap>>,
}
