// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::sync::{Arc, RwLock};

use crate::common::assembly_graph::{
    core::graph::EdgeId,
    paths::{
        bidirectional_path::{BidirectionalPath, Gap, PathGraph, PathListener},
        bidirectional_path_container::{
            BidirectionalPathMap, BidirectionalPathSet, PathContainer, PathKey,
        },
    },
};

pub type MapDataT = BidirectionalPathMap<usize>;

/// Counts occurrences of each graph edge by path identity.
#[derive(Default)]
pub struct GraphCoverageMap {
    edge_coverage: RwLock<BTreeMap<EdgeId, MapDataT>>,
}

impl GraphCoverageMap {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    pub fn from_paths(paths: &PathContainer, subscribe: bool) -> Arc<Self> {
        let coverage = Self::new();
        coverage.add_paths(paths, subscribe);
        coverage
    }

    fn edge_added(&self, edge: EdgeId, path: &BidirectionalPath) {
        let mut edges = self
            .edge_coverage
            .write()
            .expect("path coverage map lock poisoned");
        *edges
            .entry(edge)
            .or_default()
            .entry(PathKey::from(path))
            .or_default() += 1;
    }

    fn edge_removed(&self, edge: EdgeId, path: &BidirectionalPath) {
        let mut edges = self
            .edge_coverage
            .write()
            .expect("path coverage map lock poisoned");
        if let Some(paths) = edges.get_mut(&edge) {
            if let std::collections::btree_map::Entry::Occupied(mut count) =
                paths.entry(PathKey::from(path))
            {
                if *count.get() > 1 {
                    *count.get_mut() -= 1;
                } else {
                    count.remove();
                }
            }
        }
    }

    fn process_path(self: &Arc<Self>, path: &BidirectionalPath, subscribe: bool) {
        if subscribe {
            path.subscribe(self);
        }
        let mut coverage = self
            .edge_coverage
            .write()
            .expect("path coverage map lock poisoned");
        let key = PathKey::from(path);
        for edge in path.iter() {
            *coverage
                .entry(edge)
                .or_default()
                .entry(key.clone())
                .or_default() += 1;
        }
    }

    pub fn add_paths(self: &Arc<Self>, paths: &PathContainer, subscribe: bool) {
        for (path, conjugate) in paths {
            self.process_path(path, subscribe);
            self.process_path(conjugate, subscribe);
        }
    }

    pub fn subscribe(self: &Arc<Self>, path: &BidirectionalPath) {
        self.process_path(path, true);
    }

    pub fn subscribe_pair(self: &Arc<Self>, pair: (&BidirectionalPath, &BidirectionalPath)) {
        self.subscribe(pair.0);
        self.subscribe(pair.1);
    }

    pub fn get_edge_paths(&self, edge: EdgeId) -> MapDataT {
        self.edge_coverage
            .read()
            .expect("path coverage map lock poisoned")
            .get(&edge)
            .cloned()
            .unwrap_or_default()
    }

    pub fn count(&self, edge: EdgeId, path: &BidirectionalPath) -> usize {
        self.edge_coverage
            .read()
            .expect("path coverage map lock poisoned")
            .get(&edge)
            .and_then(|paths| paths.get(&PathKey::from(path)))
            .copied()
            .unwrap_or(0)
    }

    pub fn get_coverage(&self, edge: EdgeId) -> usize {
        self.edge_coverage
            .read()
            .expect("path coverage map lock poisoned")
            .get(&edge)
            .map_or(0, BTreeMap::len)
    }

    pub fn is_covered(&self, edge: EdgeId) -> bool {
        self.get_coverage(edge) > 0
    }

    pub fn is_path_covered(&self, path: &BidirectionalPath) -> bool {
        path.iter().all(|edge| self.is_covered(edge))
    }

    pub fn get_covering_paths(&self, edge: EdgeId) -> BidirectionalPathSet {
        self.edge_coverage
            .read()
            .expect("path coverage map lock poisoned")
            .get(&edge)
            .map(|paths| paths.keys().cloned().collect())
            .unwrap_or_default()
    }

    pub fn iter(&self) -> impl Iterator<Item = (EdgeId, MapDataT)> {
        self.edge_coverage
            .read()
            .expect("path coverage map lock poisoned")
            .clone()
            .into_iter()
    }

    pub fn size(&self) -> usize {
        self.edge_coverage
            .read()
            .expect("path coverage map lock poisoned")
            .len()
    }
}

impl PathListener for GraphCoverageMap {
    fn front_edge_added(&self, _: &PathGraph, edge: EdgeId, path: &BidirectionalPath, _: &Gap) {
        self.edge_added(edge, path);
    }

    fn back_edge_added(&self, _: &PathGraph, edge: EdgeId, path: &BidirectionalPath, _: &Gap) {
        self.edge_added(edge, path);
    }

    fn front_edge_removed(&self, _: &PathGraph, edge: EdgeId, path: &BidirectionalPath) {
        self.edge_removed(edge, path);
    }

    fn back_edge_removed(&self, _: &PathGraph, edge: EdgeId, path: &BidirectionalPath) {
        self.edge_removed(edge, path);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShortLoop {
    pub back_cycle_edge: EdgeId,
    pub loop_outgoing: EdgeId,
    pub loop_incoming: EdgeId,
}

pub fn get_loop_and_exit(graph: &PathGraph, forward: EdgeId) -> Option<ShortLoop> {
    let end = graph.edge_end(forward);
    let start = graph.edge_start(forward);
    if graph.outgoing_edge_count(end) != 2
        || graph.incoming_edge_count(end) != 1
        || graph.outgoing_edge_count(start) != 1
        || graph.incoming_edge_count(start) != 2
    {
        return None;
    }
    let mut edges = graph.outgoing_edges(end);
    let first = edges.next().expect("two outgoing edges");
    let second = edges.next().expect("two outgoing edges");
    let first_end = graph.edge_end(first);
    let second_end = graph.edge_end(second);
    if first_end == second_end {
        return None;
    }
    let (back_cycle_edge, loop_outgoing) = if first_end == start {
        (first, second)
    } else if second_end == start {
        (second, first)
    } else {
        return None;
    };
    let loop_incoming = graph
        .incoming_edges(start)
        .find(|&edge| edge != back_cycle_edge)?;
    Some(ShortLoop {
        back_cycle_edge,
        loop_outgoing,
        loop_incoming,
    })
}

pub fn remove_loop(
    graph: &PathGraph,
    path: &BidirectionalPath,
    coverage: &GraphCoverageMap,
    skip_identical_edges: usize,
    full_removal: bool,
) {
    let to_remove = LoopDetector::new(graph, path, coverage)
        .edges_to_remove(skip_identical_edges, full_removal);
    path.pop_back_count(graph, to_remove);
}

pub struct LoopDetector<'a> {
    graph: &'a PathGraph,
    path: &'a BidirectionalPath,
    coverage: &'a GraphCoverageMap,
}

impl<'a> LoopDetector<'a> {
    pub fn new(
        graph: &'a PathGraph,
        path: &'a BidirectionalPath,
        coverage: &'a GraphCoverageMap,
    ) -> Self {
        Self {
            graph,
            path,
            coverage,
        }
    }

    pub fn loop_edges(&self, skip_identical_edges: usize, min_cycle_appearances: usize) -> usize {
        if self.path.is_empty() {
            return 0;
        }
        let edge = self.path.back();
        let count = self.coverage.count(edge, self.path);
        let steps = skip_identical_edges.saturating_add(1);
        if count <= steps || count < min_cycle_appearances.saturating_mul(steps) {
            return 0;
        }
        let positions = self.path.find_all(edge, 0);
        assert_eq!(positions.len(), count);
        positions[count - 1] - positions[count - 1 - steps]
    }

    pub fn path_is_loop(&self, edges: usize) -> bool {
        let path = self.path.simple_path();
        if edges == 0 || path.size() <= 1 {
            return false;
        }
        for i in 0..edges {
            let edge = path.at(i);
            let start = path.size() - edges + i;
            for j in (0..=start).rev().step_by(edges) {
                if path.at(j) != edge {
                    return false;
                }
            }
        }
        true
    }

    pub fn last_loop_count(
        &self,
        skip_identical_edges: usize,
        min_cycle_appearances: usize,
    ) -> usize {
        self.last_loop_count_for_edges(self.loop_edges(skip_identical_edges, min_cycle_appearances))
    }

    pub fn last_loop_count_for_edges(&self, edges: usize) -> usize {
        if edges == 0 {
            return 0;
        }
        let path = self.path.simple_path();
        let start = path.size() - edges;
        let cycle = path.sub_path_from(start);
        (0..=start)
            .rev()
            .step_by(edges)
            .take_while(|&i| path.compare_from(i, &cycle))
            .count()
    }

    pub fn is_cycled(&self, loop_limit: usize, skip_identical_edges: &mut usize) -> bool {
        if self.path.is_empty() || self.coverage.count(self.path.back(), self.path) < loop_limit {
            return false;
        }
        *skip_identical_edges = 0;
        let mut count = self.last_loop_count(*skip_identical_edges, loop_limit);
        while count > 0 {
            if count >= loop_limit {
                return true;
            }
            *skip_identical_edges += 1;
            count = self.last_loop_count(*skip_identical_edges, loop_limit);
        }
        false
    }

    pub fn edges_to_remove(&self, skip_identical_edges: usize, full_removal: bool) -> usize {
        let edges = self.loop_edges(skip_identical_edges, 1);
        let count = self.last_loop_count_for_edges(edges);
        if self.path_is_loop(edges) || self.path.size() <= count * edges {
            self.path.size().saturating_sub(edges)
        } else if full_removal {
            count * edges
        } else {
            count.saturating_sub(1) * edges
        }
    }

    pub fn edge_in_short_loop(&self, edge: EdgeId) -> bool {
        get_loop_and_exit(self.graph, edge).is_some()
    }

    pub fn prev_edge_in_short_loop(&self) -> bool {
        let size = self.path.size();
        if size <= 2 {
            return false;
        }
        let e2 = self.path.at(size - 1);
        let e1 = self.path.at(size - 2);
        let v2 = self.graph.edge_end(e1);
        self.graph.outgoing_edge_count(v2) == 2
            && self.graph.edge_end(e2) == self.graph.edge_start(e1)
            && v2 == self.graph.edge_start(e2)
            && self.edge_in_short_loop(e1)
    }
}
