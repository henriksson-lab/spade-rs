// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{HashMap, hash_map::Entry};

use super::dijkstra_settings::{ComposedDijkstraSettings, DijkstraSettings};
use super::length_calculator::LengthCalculator;
use super::neighbours_iterator::ForwardNeighbourIteratorFactory;
use super::vertex_process_checker::VertexProcessChecker;
use super::vertex_put_checker::VertexPutChecker;
use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::directions::DirectedGraph;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};

#[derive(Clone, Copy)]
struct QueueElement {
    current: VertexId,
    previous: VertexId,
    edge: EdgeId,
}

/// Monotone radix queue with the upstream newest-first order for equal keys.
struct Queue {
    buckets: [Vec<(usize, QueueElement)>; usize::BITS as usize + 1],
    minima: [usize; usize::BITS as usize + 1],
    last: usize,
}

impl Queue {
    fn new() -> Self {
        Self {
            buckets: std::array::from_fn(|_| Vec::new()),
            minima: [usize::MAX; usize::BITS as usize + 1],
            last: 0,
        }
    }

    fn bucket(key: usize, last: usize) -> usize {
        (usize::BITS - (key ^ last).leading_zeros()) as usize
    }

    fn push(&mut self, distance: usize, current: VertexId, previous: VertexId, edge: EdgeId) {
        assert!(distance >= self.last, "radix queue distance decreased");
        let bucket = Self::bucket(distance, self.last);
        self.minima[bucket] = self.minima[bucket].min(distance);
        self.buckets[bucket].push((
            distance,
            QueueElement {
                current,
                previous,
                edge,
            },
        ));
    }

    fn pop(&mut self) -> Option<(usize, QueueElement)> {
        if self.buckets[0].is_empty() {
            let first = self.buckets.iter().position(|bucket| !bucket.is_empty())?;
            self.last = self.minima[first];
            self.minima[first] = usize::MAX;
            let mut entries = std::mem::take(&mut self.buckets[first]);
            for (key, value) in entries.drain(..) {
                let bucket = Self::bucket(key, self.last);
                self.minima[bucket] = self.minima[bucket].min(key);
                self.buckets[bucket].push((key, value));
            }
            self.buckets[first] = entries;
        }
        self.buckets[0].pop()
    }
}

pub struct Dijkstra<'a, G, S, const ENABLE_TRACEBACK: bool = false> {
    graph: &'a G,
    settings: S,
    max_vertex_number: usize,
    finished: bool,
    vertex_number: usize,
    vertex_limit_exceeded: bool,
    distances: HashMap<VertexId, usize>,
    previous_vertices: HashMap<VertexId, (VertexId, EdgeId)>,
}

impl<'a, G, S, const ENABLE_TRACEBACK: bool> Dijkstra<'a, G, S, ENABLE_TRACEBACK>
where
    G: DirectedGraph<VertexId = VertexId, EdgeId = EdgeId>,
    S: DijkstraSettings<G>,
{
    pub fn new(graph: &'a G, settings: S, max_vertex_number: usize) -> Self {
        Self {
            graph,
            settings,
            max_vertex_number,
            finished: false,
            vertex_number: 0,
            vertex_limit_exceeded: false,
            distances: HashMap::new(),
            previous_vertices: HashMap::new(),
        }
    }

    fn maybe_collect_traceback(&mut self, vertex: VertexId, next: QueueElement) {
        if ENABLE_TRACEBACK {
            self.previous_vertices
                .insert(vertex, (next.previous, next.edge));
        }
    }

    fn init(&mut self, start: VertexId, queue: &mut Queue) {
        self.vertex_number = 0;
        let capacity = if self.max_vertex_number != usize::MAX && self.max_vertex_number > 8192 {
            self.max_vertex_number.saturating_mul(2)
        } else {
            8192
        };
        self.distances.clear();
        self.distances.reserve(capacity);
        self.previous_vertices.clear();
        self.set_finished(false);
        self.settings.init(start);
        queue.push(0, start, VertexId::NONE, EdgeId::NONE);
        if ENABLE_TRACEBACK {
            self.previous_vertices
                .insert(start, (VertexId::NONE, EdgeId::NONE));
        }
    }

    fn set_finished(&mut self, state: bool) {
        self.finished = state;
    }

    fn check_put_vertex(&mut self, vertex: VertexId, edge: EdgeId, length: usize) -> bool {
        self.settings
            .check_put_vertex(self.graph, vertex, edge, length)
    }

    fn check_process_vertex(&mut self, vertex: VertexId, distance: usize) -> bool {
        self.vertex_number += 1;
        if self.vertex_number > self.max_vertex_number {
            self.vertex_limit_exceeded = true;
            return false;
        }
        self.vertex_number < self.max_vertex_number
            && self.settings.check_process_vertex(vertex, distance)
    }

    fn get_length(&self, edge: EdgeId) -> usize {
        self.settings.get_length(self.graph, edge)
    }

    fn add_neighbours_to_queue(&mut self, vertex: VertexId, distance: usize, queue: &mut Queue) {
        for neighbour in S::get_iterator(self.graph, vertex) {
            if self.distance_counted(neighbour.vertex) {
                continue;
            }

            let new_distance = self.get_length(neighbour.edge).wrapping_add(distance);
            if self.check_put_vertex(neighbour.vertex, neighbour.edge, new_distance) {
                queue.push(new_distance, neighbour.vertex, vertex, neighbour.edge);
            }
        }
    }

    pub fn finished(&self) -> bool {
        self.finished
    }

    pub fn distance_counted(&self, vertex: VertexId) -> bool {
        self.distances.contains_key(&vertex)
    }

    pub fn reached_vertex(&self, vertex: VertexId) -> bool {
        self.distance_counted(vertex)
    }

    pub fn get_distance(&self, vertex: VertexId) -> usize {
        self.distances[&vertex]
    }

    pub fn run(&mut self, start: VertexId) {
        self.run_from_vertices(start, []);
    }

    pub fn run_from_vertices(
        &mut self,
        start: VertexId,
        other_vertices: impl IntoIterator<Item = VertexId>,
    ) {
        let mut queue = Queue::new();
        self.init(start, &mut queue);
        for vertex in other_vertices {
            queue.push(0, vertex, VertexId::NONE, EdgeId::NONE);
        }

        while let Some((distance, next)) = queue.pop() {
            let vertex = next.current;
            self.maybe_collect_traceback(vertex, next);
            let Entry::Vacant(entry) = self.distances.entry(vertex) else {
                continue;
            };
            entry.insert(distance);
            if self.check_process_vertex(vertex, distance) {
                self.add_neighbours_to_queue(vertex, distance, &mut queue);
            }
        }
        self.set_finished(true);
    }

    pub fn get_shortest_path_to(&self, vertex: VertexId) -> Vec<EdgeId> {
        assert!(
            ENABLE_TRACEBACK,
            "shortest path requires Dijkstra traceback"
        );
        let Some(&(mut previous, mut edge)) = self.previous_vertices.get(&vertex) else {
            return Vec::new();
        };
        let mut path = Vec::new();
        while previous != VertexId::NONE {
            if self.graph.edge_start(edge) == previous {
                path.insert(0, edge);
            } else {
                path.push(edge);
            }
            (previous, edge) = self.previous_vertices[&previous];
        }
        path
    }

    pub fn reached(&self) -> impl Iterator<Item = (VertexId, usize)> + '_ {
        self.distances
            .iter()
            .map(|(&vertex, &distance)| (vertex, distance))
    }

    pub fn reached_vertices(&self) -> Vec<VertexId> {
        let mut result: Vec<_> = self.distances.keys().copied().collect();
        result.sort_unstable();
        result
    }

    pub fn vertex_limit_exceeded(&self) -> bool {
        self.vertex_limit_exceeded
    }
}

pub type BaseDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    VertexProcessChecker,
    VertexPutChecker,
    ForwardNeighbourIteratorFactory,
>;

pub struct DistanceCounter<'a, G> {
    dijkstra: Dijkstra<'a, G, BaseDijkstraSettings>,
    previous_start: Option<VertexId>,
}

impl<'a, G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>> DistanceCounter<'a, G> {
    pub fn new(graph: &'a G) -> Self {
        let settings = ComposedDijkstraSettings::new(
            LengthCalculator,
            VertexProcessChecker,
            VertexPutChecker,
            ForwardNeighbourIteratorFactory,
        );
        Self {
            dijkstra: Dijkstra::new(graph, settings, usize::MAX),
            previous_start: None,
        }
    }

    pub fn is_reachable(&mut self, from: VertexId, to: VertexId) -> bool {
        self.ensure_from(from);
        self.dijkstra.distance_counted(to)
    }

    pub fn distance(&mut self, from: VertexId, to: VertexId) -> usize {
        self.ensure_from(from);
        self.dijkstra.get_distance(to)
    }

    fn ensure_from(&mut self, from: VertexId) {
        if self.previous_start != Some(from) {
            self.dijkstra.run(from);
            self.previous_start = Some(from);
        }
    }
}
