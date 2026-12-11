// Copyright (c) 2019 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

use super::scaffold_graph::{ScaffoldEdge, ScaffoldGraph};
use super::scaffold_vertex::ScaffoldVertex;
use super::scaffold_vertex_predicates::ScaffoldVertexPredicate;

pub struct SimpleScaffoldGraphLengthCalculator;

impl SimpleScaffoldGraphLengthCalculator {
    pub fn get_length(&self, _edge: &ScaffoldEdge) -> usize {
        1
    }
}

pub struct DistanceBasedScaffoldGraphLengthCalculator<'a, 'g> {
    graph: &'a ScaffoldGraph<'g>,
}

impl<'a, 'g> DistanceBasedScaffoldGraphLengthCalculator<'a, 'g> {
    pub fn new(graph: &'a ScaffoldGraph<'g>) -> Self {
        Self { graph }
    }

    pub fn get_length(&self, edge: &ScaffoldEdge) -> usize {
        self.graph
            .edge_length(edge)
            .wrapping_add(self.graph.vertex_length(edge.get_end()))
    }
}

pub struct ScaffoldBarcodedPathPutChecker<'a> {
    first: ScaffoldVertex,
    second: ScaffoldVertex,
    predicate: &'a dyn ScaffoldVertexPredicate,
}

impl<'a> ScaffoldBarcodedPathPutChecker<'a> {
    pub fn new(
        first: ScaffoldVertex,
        second: ScaffoldVertex,
        predicate: &'a dyn ScaffoldVertexPredicate,
    ) -> Self {
        Self {
            first,
            second,
            predicate,
        }
    }

    pub fn check(&self, vertex: &ScaffoldVertex, distance: usize) -> bool {
        let target_reached = distance > 0 && (vertex == &self.first || vertex == &self.second);
        !target_reached && self.predicate.check(vertex)
    }
}

pub struct StartPredicateProcessChecker<'a> {
    start: ScaffoldVertex,
    predicate: &'a dyn ScaffoldVertexPredicate,
}

impl<'a> StartPredicateProcessChecker<'a> {
    pub fn new(start: ScaffoldVertex, predicate: &'a dyn ScaffoldVertexPredicate) -> Self {
        Self { start, predicate }
    }

    pub fn check(&self, vertex: &ScaffoldVertex) -> bool {
        vertex == &self.start || !self.predicate.check(vertex)
    }
}

pub struct TrivialScaffoldPutChecker;

impl TrivialScaffoldPutChecker {
    pub fn check(&self, _vertex: &ScaffoldVertex, _distance: usize) -> bool {
        true
    }
}

enum SearchSettings<'a> {
    PredicateBased(StartPredicateProcessChecker<'a>),
    Bounded {
        put_checker: ScaffoldBarcodedPathPutChecker<'a>,
        length_bound: usize,
        forward: bool,
        target_reached: bool,
    },
}

pub struct ScaffoldDijkstra<'a, 'g> {
    graph: &'a ScaffoldGraph<'g>,
    settings: SearchSettings<'a>,
    max_vertex_number: usize,
    distances: BTreeMap<ScaffoldVertex, usize>,
}

pub type PredicateBasedScaffoldDijkstra<'a, 'g> = ScaffoldDijkstra<'a, 'g>;
pub type ForwardBoundedScaffoldDijkstra<'a, 'g> = ScaffoldDijkstra<'a, 'g>;
pub type BackwardBoundedScaffoldDijkstra<'a, 'g> = ScaffoldDijkstra<'a, 'g>;

impl<'a, 'g> ScaffoldDijkstra<'a, 'g> {
    fn new(
        graph: &'a ScaffoldGraph<'g>,
        settings: SearchSettings<'a>,
        max_vertex_number: usize,
    ) -> Self {
        Self {
            graph,
            settings,
            max_vertex_number,
            distances: BTreeMap::new(),
        }
    }

    pub fn run(&mut self, start: ScaffoldVertex) {
        self.distances.clear();
        let mut sequence = 0;
        let mut queue = BinaryHeap::from([(Reverse(0), sequence, start)]);
        let graph = self.graph;

        while let Some((Reverse(distance), _, vertex)) = queue.pop() {
            if self.distance_counted(&vertex) {
                continue;
            }
            self.distances.insert(vertex.clone(), distance);
            if self.distances.len() >= self.max_vertex_number {
                continue;
            }

            let (forward, process) = match &mut self.settings {
                SearchSettings::PredicateBased(checker) => (true, checker.check(&vertex)),
                SearchSettings::Bounded {
                    forward,
                    put_checker,
                    length_bound,
                    target_reached,
                } => {
                    let target = if *forward {
                        &put_checker.second
                    } else {
                        &put_checker.first
                    };
                    *target_reached |= &vertex == target;
                    (*forward, !*target_reached && distance <= *length_bound)
                }
            };
            if !process {
                continue;
            }

            let edges = graph.adjacent_edges(&vertex, forward);
            for edge in edges {
                let next = if forward {
                    edge.get_end()
                } else {
                    edge.get_start()
                };
                if self.distance_counted(next) {
                    continue;
                }
                let (length, put) = match &self.settings {
                    SearchSettings::PredicateBased(_) => {
                        let length = distance.wrapping_add(
                            DistanceBasedScaffoldGraphLengthCalculator::new(graph).get_length(edge),
                        );
                        (length, TrivialScaffoldPutChecker.check(next, length))
                    }
                    SearchSettings::Bounded { put_checker, .. } => {
                        let length = distance
                            .wrapping_add(SimpleScaffoldGraphLengthCalculator.get_length(edge));
                        (length, put_checker.check(next, length))
                    }
                };
                if put {
                    sequence += 1;
                    queue.push((Reverse(length), sequence, next.clone()));
                }
            }
        }
    }

    pub fn reached_vertices(&self) -> impl ExactSizeIterator<Item = &ScaffoldVertex> {
        self.distances.keys()
    }

    pub fn distance_counted(&self, vertex: &ScaffoldVertex) -> bool {
        self.distances.contains_key(vertex)
    }

    pub fn reached_vertex(&self, vertex: &ScaffoldVertex) -> bool {
        self.distance_counted(vertex)
    }

    pub fn get_distance(&self, vertex: &ScaffoldVertex) -> usize {
        self.distances[vertex]
    }

    pub fn vertex_limit_exceeded(&self) -> bool {
        self.distances.len() > self.max_vertex_number
    }
}

pub struct ScaffoldDijkstraHelper;

impl ScaffoldDijkstraHelper {
    pub fn create_predicate_based_scaffold_dijkstra<'a, 'g>(
        graph: &'a ScaffoldGraph<'g>,
        start: ScaffoldVertex,
        predicate: &'a dyn ScaffoldVertexPredicate,
        max_vertex_number: usize,
    ) -> PredicateBasedScaffoldDijkstra<'a, 'g> {
        ScaffoldDijkstra::new(
            graph,
            SearchSettings::PredicateBased(StartPredicateProcessChecker::new(start, predicate)),
            max_vertex_number,
        )
    }

    pub fn create_forward_bounded_scaffold_dijkstra<'a, 'g>(
        graph: &'a ScaffoldGraph<'g>,
        first: ScaffoldVertex,
        second: ScaffoldVertex,
        length_bound: usize,
        predicate: &'a dyn ScaffoldVertexPredicate,
        max_vertex_number: usize,
    ) -> ForwardBoundedScaffoldDijkstra<'a, 'g> {
        ScaffoldDijkstra::new(
            graph,
            SearchSettings::Bounded {
                put_checker: ScaffoldBarcodedPathPutChecker::new(first, second, predicate),
                length_bound,
                forward: true,
                target_reached: false,
            },
            max_vertex_number,
        )
    }

    pub fn create_backward_bounded_scaffold_dijkstra<'a, 'g>(
        graph: &'a ScaffoldGraph<'g>,
        first: ScaffoldVertex,
        second: ScaffoldVertex,
        length_bound: usize,
        predicate: &'a dyn ScaffoldVertexPredicate,
        max_vertex_number: usize,
    ) -> BackwardBoundedScaffoldDijkstra<'a, 'g> {
        ScaffoldDijkstra::new(
            graph,
            SearchSettings::Bounded {
                put_checker: ScaffoldBarcodedPathPutChecker::new(first, second, predicate),
                length_bound,
                forward: false,
                target_reached: false,
            },
            max_vertex_number,
        )
    }
}
