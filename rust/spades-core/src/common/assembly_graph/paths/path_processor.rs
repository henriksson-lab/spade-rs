// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeSet, BinaryHeap, HashMap, hash_map::Entry};
use std::ops::ControlFlow;

use crate::common::adt::bag::Bag;
use crate::common::adt::small_pod_vector::SmallPodVector;

use super::super::core::coverage::CoverageIndex;
use super::super::core::debruijn_data::DeBruijnDataMaster;
use super::super::core::graph_core::{EdgeId, GraphCore, VertexId};

type Graph = GraphCore<DeBruijnDataMaster>;

pub fn print_path(graph: &Graph, edges: &[EdgeId]) -> String {
    let mut result = String::new();
    for (i, &edge) in edges.iter().enumerate() {
        if i != 0 {
            result.push_str(" -> ");
        }
        result.push_str(&graph.edge_str(edge));
    }
    result
}

pub trait PathCallback {
    fn handle_reversed_path(&mut self, reversed_path: &[EdgeId]);
}

fn reverse_path(path: &[EdgeId]) -> Vec<EdgeId> {
    path.iter().rev().copied().collect()
}

pub struct PathProcessor<'g> {
    graph: &'g Graph,
    start: VertexId,
    distances: HashMap<VertexId, usize>,
    vertex_limit_exceeded: bool,
}

impl<'g> PathProcessor<'g> {
    pub const MAX_CALL_CNT: usize = 3000;
    pub const MAX_DIJKSTRA_VERTICES: usize = 3000;
    pub const VERTEX_USAGE_ENABLE_THRESHOLD: usize = 500;
    pub const MAX_VERTEX_USAGE: usize = 5;

    pub fn new(
        graph: &'g Graph,
        start: VertexId,
        length_bound: usize,
        dijkstra_vertex_limit: usize,
    ) -> Self {
        let distances =
            bounded_forward_distances(graph, start, length_bound, dijkstra_vertex_limit);
        let vertex_limit_exceeded = distances.len() > dijkstra_vertex_limit;
        Self {
            graph,
            start,
            distances,
            vertex_limit_exceeded,
        }
    }

    /// Bit 1 indicates a Dijkstra limit and bit 0 a traversal limit.
    pub fn process(
        &self,
        end: VertexId,
        min_len: usize,
        max_len: usize,
        callback: &mut (impl PathCallback + ?Sized),
        edge_depth_bound: usize,
    ) -> i32 {
        let mut report_path = |path: &[EdgeId]| {
            callback.handle_reversed_path(path);
            ControlFlow::Continue(())
        };
        let mut traversal = Traversal::new(
            self,
            end,
            min_len,
            max_len,
            &mut report_path,
            edge_depth_bound,
        );
        (i32::from(self.vertex_limit_exceeded) << 1) | i32::from(traversal.go().is_break())
    }

    pub(super) fn has_path(&self, end: VertexId, min_len: usize, max_len: usize) -> bool {
        let mut first_path = |_: &[EdgeId]| ControlFlow::Break(TraversalStop::FoundPath);
        let mut traversal =
            Traversal::new(self, end, min_len, max_len, &mut first_path, usize::MAX);
        matches!(traversal.go(), ControlFlow::Break(TraversalStop::FoundPath))
    }
}

/// The bounded forward specialization of the upstream Dijkstra helper.
fn bounded_forward_distances(
    graph: &Graph,
    start: VertexId,
    length_bound: usize,
    vertex_limit: usize,
) -> HashMap<VertexId, usize> {
    let mut distances = HashMap::new();
    let mut queue = BinaryHeap::from([(Reverse(0_usize), 0_usize, start)]);
    let mut insertion_order = 0;
    while let Some((Reverse(distance), _, vertex)) = queue.pop() {
        let Entry::Vacant(entry) = distances.entry(vertex) else {
            continue;
        };
        entry.insert(distance);

        // Distances remain available once settled, even if expansion has stopped.
        if distances.len() >= vertex_limit || distance > length_bound {
            continue;
        }
        for edge in graph.outgoing_edges(vertex) {
            let next_vertex = graph.edge_end(edge);
            if distances.contains_key(&next_vertex) {
                continue;
            }
            if let Some(next_distance) = distance.checked_add(graph.edge_length(edge))
                && next_distance <= length_bound
            {
                insertion_order += 1;
                // The radix queue returns the most recently queued equal key first.
                queue.push((Reverse(next_distance), insertion_order, next_vertex));
            }
        }
    }
    distances
}

enum TraversalStop {
    Limit,
    FoundPath,
}

struct Traversal<'a, 'g, F> {
    outer: &'a PathProcessor<'g>,
    end: VertexId,
    min_len: usize,
    max_len: usize,
    report_path: &'a mut F,
    edge_depth_bound: usize,
    curr_len: usize,
    call_cnt: usize,
    reversed_edge_path: Vec<EdgeId>,
    vertex_cnts: Bag<VertexId>,
    usage_limit_triggered: bool,
}

impl<'a, 'g, F: FnMut(&[EdgeId]) -> ControlFlow<TraversalStop>> Traversal<'a, 'g, F> {
    fn new(
        outer: &'a PathProcessor<'g>,
        end: VertexId,
        min_len: usize,
        max_len: usize,
        report_path: &'a mut F,
        edge_depth_bound: usize,
    ) -> Self {
        let mut vertex_cnts = Bag::new();
        vertex_cnts.put(&end);
        Self {
            outer,
            end,
            min_len,
            max_len,
            report_path,
            edge_depth_bound,
            curr_len: 0,
            call_cnt: 0,
            reversed_edge_path: Vec::with_capacity(PathProcessor::MAX_CALL_CNT),
            vertex_cnts,
            usage_limit_triggered: false,
        }
    }

    fn push(&mut self, edge: EdgeId, start: VertexId) {
        self.curr_len = self
            .curr_len
            .wrapping_add(self.outer.graph.edge_length(edge));
        self.reversed_edge_path.push(edge);
        self.vertex_cnts.put(&start);
    }

    fn pop(&mut self) {
        let edge = self
            .reversed_edge_path
            .pop()
            .expect("path traversal stack is empty");
        let graph = self.outer.graph;
        let length = graph.edge_length(edge);
        debug_assert!(self.curr_len >= length);
        self.vertex_cnts.take(&graph.edge_start(edge));
        self.curr_len = self.curr_len.wrapping_sub(length);
    }

    fn can_go(&mut self, edge: EdgeId, start: VertexId) -> bool {
        let Some(&distance) = self.outer.distances.get(&start) else {
            return false;
        };
        let length = distance
            .wrapping_add(self.outer.graph.edge_length(edge))
            .wrapping_add(self.curr_len);
        if length > self.max_len || self.reversed_edge_path.len() >= self.edge_depth_bound {
            return false;
        }
        if self.call_cnt >= PathProcessor::VERTEX_USAGE_ENABLE_THRESHOLD
            && self.vertex_cnts.mult(&start) >= PathProcessor::MAX_VERTEX_USAGE
        {
            self.usage_limit_triggered = true;
            return false;
        }
        true
    }

    fn go_from(&mut self, vertex: VertexId, min_len: usize) -> ControlFlow<TraversalStop> {
        self.call_cnt += 1;
        if self.call_cnt >= PathProcessor::MAX_CALL_CNT {
            return ControlFlow::Break(TraversalStop::Limit);
        }
        if vertex == self.outer.start && self.curr_len >= min_len {
            (self.report_path)(&self.reversed_edge_path)?;
        }

        let graph = self.outer.graph;
        let distances = &self.outer.distances;
        let mut incoming = SmallPodVector::<EdgeId, 4>::new();
        for edge in graph.incoming_edges(vertex) {
            if distances.contains_key(&graph.edge_start(edge)) {
                incoming.push_back(edge);
            }
        }
        // Keep adjacency order for ties because the traversal can hit its call limit.
        incoming.sort_by(|&first, &second| {
            let first_dist = distances[&graph.edge_start(first)];
            let second_dist = distances[&graph.edge_start(second)];
            first_dist.cmp(&second_dist).then_with(|| {
                CoverageIndex
                    .coverage(graph, second)
                    .partial_cmp(&CoverageIndex.coverage(graph, first))
                    .unwrap_or(Ordering::Equal)
            })
        });

        for &edge in &incoming {
            let start = graph.edge_start(edge);
            if self.can_go(edge, start) {
                self.push(edge, start);
                let outcome = self.go_from(start, min_len);
                self.pop();
                outcome?;
            }
        }
        ControlFlow::Continue(())
    }

    fn go(&mut self) -> ControlFlow<TraversalStop> {
        if !self
            .outer
            .distances
            .get(&self.end)
            .is_some_and(|&dist| dist <= self.max_len)
        {
            return ControlFlow::Continue(());
        }
        let outcome = self.go_from(self.end, self.min_len);
        debug_assert_eq!(self.curr_len, 0);
        debug_assert!(self.reversed_edge_path.is_empty());
        self.vertex_cnts.take(&self.end);
        debug_assert_eq!(self.vertex_cnts.size(), 0);
        outcome?;
        if self.usage_limit_triggered {
            return ControlFlow::Break(TraversalStop::Limit);
        }
        ControlFlow::Continue(())
    }
}

pub fn process_paths(
    graph: &Graph,
    min_len: usize,
    max_len: usize,
    start: VertexId,
    end: VertexId,
    callback: &mut (impl PathCallback + ?Sized),
    max_edge_cnt: usize,
) -> i32 {
    PathProcessor::new(graph, start, max_len, PathProcessor::MAX_DIJKSTRA_VERTICES).process(
        end,
        min_len,
        max_len,
        callback,
        max_edge_cnt,
    )
}

pub struct AdapterCallback<F> {
    callback: F,
    reverse: bool,
}

impl<F: FnMut(&[EdgeId])> AdapterCallback<F> {
    pub fn new(callback: F, reverse: bool) -> Self {
        Self { callback, reverse }
    }
}

impl<F: FnMut(&[EdgeId])> PathCallback for AdapterCallback<F> {
    fn handle_reversed_path(&mut self, path: &[EdgeId]) {
        if self.reverse {
            (self.callback)(&reverse_path(path));
        } else {
            (self.callback)(path);
        }
    }
}

pub struct BestPathStorage<C> {
    comparator: C,
    best_path: Option<Vec<EdgeId>>,
}

impl<C: FnMut(&[EdgeId], &[EdgeId]) -> bool> BestPathStorage<C> {
    pub fn new(_graph: &Graph, comparator: C) -> Self {
        Self {
            comparator,
            best_path: None,
        }
    }

    pub fn best_path(&self) -> Option<&[EdgeId]> {
        self.best_path.as_deref()
    }
}

impl<C: FnMut(&[EdgeId], &[EdgeId]) -> bool> PathCallback for BestPathStorage<C> {
    fn handle_reversed_path(&mut self, path: &[EdgeId]) {
        if self
            .best_path
            .as_deref()
            .is_none_or(|best| (self.comparator)(path, best))
        {
            self.best_path = Some(path.to_vec());
        }
    }
}

pub struct PathStorageCallback {
    paths: Vec<Vec<EdgeId>>,
}

impl PathStorageCallback {
    pub fn new(_graph: &Graph) -> Self {
        Self { paths: Vec::new() }
    }

    pub fn size(&self) -> usize {
        self.paths.len()
    }

    pub fn paths(&self) -> &[Vec<EdgeId>] {
        &self.paths
    }
}

impl PathCallback for PathStorageCallback {
    fn handle_reversed_path(&mut self, path: &[EdgeId]) {
        self.paths.push(reverse_path(path));
    }
}

pub struct NonEmptyPathCounter {
    count: usize,
    paths: Vec<Vec<EdgeId>>,
}

impl NonEmptyPathCounter {
    pub fn new(_graph: &Graph) -> Self {
        Self {
            count: 0,
            paths: Vec::new(),
        }
    }

    pub fn count(&self) -> usize {
        self.count
    }

    pub fn paths(&self) -> &[Vec<EdgeId>] {
        &self.paths
    }
}

impl PathCallback for NonEmptyPathCounter {
    fn handle_reversed_path(&mut self, path: &[EdgeId]) {
        if !path.is_empty() {
            self.count += 1;
            self.paths.push(reverse_path(path));
        }
    }
}

pub struct VertexLabelerCallback<'g> {
    graph: &'g Graph,
    count: usize,
    vertices: BTreeSet<VertexId>,
}

impl<'g> VertexLabelerCallback<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self {
            graph,
            count: 0,
            vertices: BTreeSet::new(),
        }
    }

    pub fn vertices(&self) -> &BTreeSet<VertexId> {
        &self.vertices
    }

    pub fn count(&self) -> usize {
        self.count
    }
}

impl PathCallback for VertexLabelerCallback<'_> {
    fn handle_reversed_path(&mut self, path: &[EdgeId]) {
        for &edge in path {
            self.vertices.insert(self.graph.edge_start(edge));
            self.vertices.insert(self.graph.edge_end(edge));
            self.count += 1;
        }
    }
}

pub struct DistancesLengthsCallback<'g> {
    graph: &'g Graph,
    distances: BTreeSet<usize>,
}

impl<'g> DistancesLengthsCallback<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self {
            graph,
            distances: BTreeSet::new(),
        }
    }

    pub fn distances(&self) -> Vec<usize> {
        self.distances.iter().copied().collect()
    }
}

impl PathCallback for DistancesLengthsCallback<'_> {
    fn handle_reversed_path(&mut self, path: &[EdgeId]) {
        let length = path.iter().fold(0_usize, |length, &edge| {
            length.wrapping_add(self.graph.edge_length(edge))
        });
        self.distances.insert(length);
    }
}
