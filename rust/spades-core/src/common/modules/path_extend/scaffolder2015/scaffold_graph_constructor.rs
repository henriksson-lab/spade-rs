// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::auxiliary_graphs::scaffold_graph::scaffold_graph::{
    ScaffoldEdge, ScaffoldGraph,
};
use crate::common::auxiliary_graphs::scaffold_graph::scaffold_graph_dijkstra::ScaffoldDijkstraHelper;
use crate::common::auxiliary_graphs::scaffold_graph::scaffold_vertex::ScaffoldVertex;
use crate::common::auxiliary_graphs::scaffold_graph::scaffold_vertex_predicates::ScaffoldVertexPredicate;
use crate::common::math::xmath::ge;

use super::connection_condition2015::{ConnectionCondition, EdgeSet, SharedConnectionCondition};

pub type ConnectionConditions<'a> = Vec<SharedConnectionCondition<'a>>;

pub trait ScaffoldGraphConstructor<'g>: Sized {
    fn construct(self) -> ScaffoldGraph<'g>;
}

pub struct BaseScaffoldGraphConstructor<'g> {
    graph: ScaffoldGraph<'g>,
}

impl<'g> BaseScaffoldGraphConstructor<'g> {
    pub fn new(assembly_graph: &'g Graph) -> Self {
        Self {
            graph: ScaffoldGraph::new(assembly_graph),
        }
    }

    fn construct_from_edge_conditions(
        &mut self,
        edge_condition: impl Fn(EdgeId) -> bool,
        conditions: &[SharedConnectionCondition<'_>],
        use_terminal_vertices_only: bool,
    ) {
        let assembly_graph = self.graph.assembly_graph();
        for edge in assembly_graph.edges().filter(|&edge| edge_condition(edge)) {
            self.graph.add_vertex(edge.into());
        }
        self.construct_from_conditions(conditions, use_terminal_vertices_only);
    }

    fn construct_from_set(
        &mut self,
        edges: &EdgeSet,
        conditions: &[SharedConnectionCondition<'_>],
        use_terminal_vertices_only: bool,
    ) {
        self.graph
            .add_vertices(edges.iter().copied().map(ScaffoldVertex::from));
        self.construct_from_conditions(conditions, use_terminal_vertices_only);
    }

    fn construct_from_conditions(
        &mut self,
        conditions: &[SharedConnectionCondition<'_>],
        use_terminal_vertices_only: bool,
    ) {
        for condition in conditions {
            self.construct_from_single_condition(
                condition.as_ref(),
                condition.is_last() || use_terminal_vertices_only,
            );
        }
    }

    fn construct_from_single_condition(
        &mut self,
        condition: &dyn ConnectionCondition,
        use_terminal_vertices_only: bool,
    ) {
        let vertices: Vec<_> = self.graph.vertices().cloned().collect();
        for vertex in vertices {
            if use_terminal_vertices_only && self.graph.outgoing_edge_count(&vertex) > 0 {
                continue;
            }

            let edge = vertex.get_first_edge();
            for (connected, weight) in condition.connected_with(edge) {
                let connected = ScaffoldVertex::from(connected);
                if self.graph.exists_vertex(&connected)
                    && (!use_terminal_vertices_only
                        || self.graph.incoming_edge_count(&connected) == 0)
                {
                    self.graph.add_edge(
                        edge.into(),
                        connected,
                        condition.get_lib_index(),
                        weight,
                        0,
                    );
                }
            }
        }
    }

    pub fn filter_edges_parallel<T: Sync>(
        in_edges: &[T],
        threads: usize,
        num_log_blocks: usize,
        edge_constructor: impl Fn(&T) -> Option<ScaffoldEdge> + Sync,
        log_progress: impl Fn(usize, usize) + Sync,
    ) -> Vec<ScaffoldEdge> {
        if in_edges.is_empty() {
            return Vec::new();
        }

        let total = in_edges.len();
        let counter = AtomicUsize::new(0);
        let block_size = total.checked_div(num_log_blocks).unwrap_or(0);
        let mut results = Vec::new();
        thread::scope(|scope| {
            let handles: Vec<_> = in_edges
                .chunks(total.div_ceil(threads.max(1)))
                .map(|chunk| {
                    let counter = &counter;
                    let edge_constructor = &edge_constructor;
                    let log_progress = &log_progress;
                    scope.spawn(move || {
                        let mut kept = Vec::new();
                        for edge in chunk {
                            kept.extend(edge_constructor(edge));
                            let done = counter.fetch_add(1, Ordering::Relaxed) + 1;
                            if block_size != 0 && done % block_size == 0 {
                                log_progress(done, total);
                            }
                        }
                        kept
                    })
                })
                .collect();
            for handle in handles {
                results.extend(
                    handle
                        .join()
                        .expect("scaffold graph scoring worker panicked"),
                );
            }
        });
        results
    }
}

pub struct SimpleScaffoldGraphConstructor<'a, 'g> {
    base: BaseScaffoldGraphConstructor<'g>,
    edge_set: &'a EdgeSet,
    conditions: &'a [SharedConnectionCondition<'a>],
}

impl<'a, 'g> SimpleScaffoldGraphConstructor<'a, 'g> {
    pub fn new(
        assembly_graph: &'g Graph,
        edge_set: &'a EdgeSet,
        conditions: &'a [SharedConnectionCondition<'a>],
    ) -> Self {
        Self {
            base: BaseScaffoldGraphConstructor::new(assembly_graph),
            edge_set,
            conditions,
        }
    }

    pub fn construct(self) -> ScaffoldGraph<'g> {
        ScaffoldGraphConstructor::construct(self)
    }
}

impl<'g> ScaffoldGraphConstructor<'g> for SimpleScaffoldGraphConstructor<'_, 'g> {
    fn construct(mut self) -> ScaffoldGraph<'g> {
        self.base
            .construct_from_set(self.edge_set, self.conditions, false);
        self.base.graph
    }
}

pub struct DefaultScaffoldGraphConstructor<'a, 'g, P> {
    simple: SimpleScaffoldGraphConstructor<'a, 'g>,
    edge_condition: P,
}

impl<'a, 'g, P: Fn(EdgeId) -> bool> DefaultScaffoldGraphConstructor<'a, 'g, P> {
    pub fn new(
        assembly_graph: &'g Graph,
        edge_set: &'a EdgeSet,
        conditions: &'a [SharedConnectionCondition<'a>],
        edge_condition: P,
    ) -> Self {
        Self {
            simple: SimpleScaffoldGraphConstructor::new(assembly_graph, edge_set, conditions),
            edge_condition,
        }
    }

    pub fn construct(self) -> ScaffoldGraph<'g> {
        ScaffoldGraphConstructor::construct(self)
    }
}

impl<'g, P: Fn(EdgeId) -> bool> ScaffoldGraphConstructor<'g>
    for DefaultScaffoldGraphConstructor<'_, 'g, P>
{
    fn construct(mut self) -> ScaffoldGraph<'g> {
        self.simple
            .base
            .construct_from_set(self.simple.edge_set, self.simple.conditions, false);
        self.simple.base.construct_from_edge_conditions(
            self.edge_condition,
            self.simple.conditions,
            false,
        );
        self.simple.base.graph
    }
}

pub type EdgePairPredicate<'a> = dyn Fn(&ScaffoldEdge) -> bool + Sync + 'a;
pub type EdgePairScoreFunction<'a> = dyn Fn(&ScaffoldEdge) -> f64 + Sync + 'a;

pub struct PredicateScaffoldGraphFilter<'a, 'g> {
    base: BaseScaffoldGraphConstructor<'g>,
    old_graph: &'a ScaffoldGraph<'g>,
    predicate: &'a EdgePairPredicate<'a>,
    max_threads: usize,
}

impl<'a, 'g> PredicateScaffoldGraphFilter<'a, 'g> {
    pub fn new(
        assembly_graph: &'g Graph,
        old_graph: &'a ScaffoldGraph<'g>,
        predicate: &'a EdgePairPredicate<'a>,
        max_threads: usize,
    ) -> Self {
        Self {
            base: BaseScaffoldGraphConstructor::new(assembly_graph),
            old_graph,
            predicate,
            max_threads,
        }
    }

    fn construct_from_graph_and_predicate(
        &mut self,
        old_graph: &ScaffoldGraph<'g>,
        predicate: &EdgePairPredicate<'_>,
    ) {
        self.base.graph.add_vertices(old_graph.vertices().cloned());
        let edges: Vec<_> = old_graph.edges().cloned().collect();
        let kept = BaseScaffoldGraphConstructor::filter_edges_parallel(
            &edges,
            self.max_threads,
            10,
            |edge| predicate(edge).then(|| edge.clone()),
            |_, _| {},
        );
        for edge in &kept {
            self.base.graph.add_edge_from(edge);
        }
    }
}

impl<'g> ScaffoldGraphConstructor<'g> for PredicateScaffoldGraphFilter<'_, 'g> {
    fn construct(mut self) -> ScaffoldGraph<'g> {
        self.construct_from_graph_and_predicate(self.old_graph, self.predicate);
        self.base.graph
    }
}

pub struct ScoreFunctionScaffoldGraphFilter<'a, 'g> {
    base: BaseScaffoldGraphConstructor<'g>,
    old_graph: &'a ScaffoldGraph<'g>,
    score_function: &'a EdgePairScoreFunction<'a>,
    score_threshold: f64,
    num_threads: usize,
}

impl<'a, 'g> ScoreFunctionScaffoldGraphFilter<'a, 'g> {
    pub fn new(
        assembly_graph: &'g Graph,
        old_graph: &'a ScaffoldGraph<'g>,
        score_function: &'a EdgePairScoreFunction<'a>,
        score_threshold: f64,
        num_threads: usize,
    ) -> Self {
        Self {
            base: BaseScaffoldGraphConstructor::new(assembly_graph),
            old_graph,
            score_function,
            score_threshold,
            num_threads,
        }
    }

    fn construct_from_graph_and_score(
        &mut self,
        graph: &ScaffoldGraph<'g>,
        score_function: &EdgePairScoreFunction<'_>,
        score_threshold: f64,
        threads: usize,
    ) {
        self.base.graph.add_vertices(graph.vertices().cloned());
        let edges: Vec<_> = graph.edges().cloned().collect();
        let kept = BaseScaffoldGraphConstructor::filter_edges_parallel(
            &edges,
            threads,
            25,
            |edge| {
                let score = score_function(edge);
                ge(score, score_threshold).then(|| {
                    ScaffoldEdge::new(
                        edge.get_start().clone(),
                        edge.get_end().clone(),
                        edge.get_color(),
                        score,
                        edge.get_length(),
                    )
                })
            },
            |_, _| {},
        );
        for edge in &kept {
            self.base.graph.add_edge_from(edge);
        }
    }
}

impl<'g> ScaffoldGraphConstructor<'g> for ScoreFunctionScaffoldGraphFilter<'_, 'g> {
    fn construct(mut self) -> ScaffoldGraph<'g> {
        self.construct_from_graph_and_score(
            self.old_graph,
            self.score_function,
            self.score_threshold,
            self.num_threads,
        );
        self.base.graph
    }
}

pub struct ScaffoldVertexPairChunk {
    pub vertex: ScaffoldVertex,
    pub candidates: Vec<ScaffoldVertex>,
}

impl ScaffoldVertexPairChunk {
    pub fn new(
        vertex: ScaffoldVertex,
        candidates: impl IntoIterator<Item = ScaffoldVertex>,
    ) -> Self {
        Self {
            vertex,
            candidates: candidates.into_iter().collect(),
        }
    }
}

pub struct ScoreFunctionGraphConstructor<'a, 'g> {
    base: BaseScaffoldGraphConstructor<'g>,
    chunks: Vec<ScaffoldVertexPairChunk>,
    score_function: &'a EdgePairScoreFunction<'a>,
    score_threshold: f64,
    num_threads: usize,
}

impl<'a, 'g> ScoreFunctionGraphConstructor<'a, 'g> {
    pub fn new(
        assembly_graph: &'g Graph,
        chunks: Vec<ScaffoldVertexPairChunk>,
        score_function: &'a EdgePairScoreFunction<'a>,
        score_threshold: f64,
        num_threads: usize,
    ) -> Self {
        Self {
            base: BaseScaffoldGraphConstructor::new(assembly_graph),
            chunks,
            score_function,
            score_threshold,
            num_threads,
        }
    }

    fn construct_from_score(
        &mut self,
        score_function: &EdgePairScoreFunction<'_>,
        score_threshold: f64,
    ) {
        self.base
            .graph
            .add_vertices(self.chunks.iter().map(|chunk| chunk.vertex.clone()));
        let mut pairs = Vec::new();
        for chunk in &self.chunks {
            let conjugate = self.base.graph.conjugate_vertex(&chunk.vertex);
            for second in &chunk.candidates {
                if second != &chunk.vertex && second != &conjugate {
                    pairs.push((&chunk.vertex, second));
                }
            }
        }

        let kept = BaseScaffoldGraphConstructor::filter_edges_parallel(
            &pairs,
            self.num_threads,
            100,
            |&(first, second)| {
                let probe = ScaffoldEdge::new(first.clone(), second.clone(), 0, 0.0, 0);
                let score = score_function(&probe);
                ge(score, score_threshold)
                    .then(|| ScaffoldEdge::new(first.clone(), second.clone(), 0, score, 0))
            },
            |_, _| {},
        );
        for edge in kept {
            self.base.graph.add_edge_simple(edge);
        }
    }
}

impl<'g> ScaffoldGraphConstructor<'g> for ScoreFunctionGraphConstructor<'_, 'g> {
    fn construct(mut self) -> ScaffoldGraph<'g> {
        self.construct_from_score(self.score_function, self.score_threshold);
        self.base.graph
    }
}

pub struct ScaffoldSubgraphConstructor<'a, 'g> {
    base: BaseScaffoldGraphConstructor<'g>,
    vertex_condition: &'a dyn ScaffoldVertexPredicate,
    large_graph: &'a ScaffoldGraph<'g>,
    distance_threshold: usize,
}

impl<'a, 'g> ScaffoldSubgraphConstructor<'a, 'g> {
    pub fn new(
        assembly_graph: &'g Graph,
        vertex_condition: &'a dyn ScaffoldVertexPredicate,
        large_graph: &'a ScaffoldGraph<'g>,
        distance_threshold: usize,
    ) -> Self {
        Self {
            base: BaseScaffoldGraphConstructor::new(assembly_graph),
            vertex_condition,
            large_graph,
            distance_threshold,
        }
    }
}

impl<'g> ScaffoldGraphConstructor<'g> for ScaffoldSubgraphConstructor<'_, 'g> {
    fn construct(mut self) -> ScaffoldGraph<'g> {
        let graph = &mut self.base.graph;
        graph.add_vertices(
            self.large_graph
                .vertices()
                .filter(|vertex| self.vertex_condition.check(vertex))
                .cloned(),
        );
        let vertices: Vec<_> = graph.vertices().cloned().collect();
        for vertex in vertices {
            let mut dijkstra = ScaffoldDijkstraHelper::create_predicate_based_scaffold_dijkstra(
                self.large_graph,
                vertex.clone(),
                self.vertex_condition,
                usize::MAX,
            );
            dijkstra.run(vertex.clone());
            for reached in dijkstra.reached_vertices() {
                let distance = dijkstra.get_distance(reached);
                if distance < self.distance_threshold
                    && self.vertex_condition.check(reached)
                    && reached != &vertex
                {
                    graph.add_edge(vertex.clone(), reached.clone(), usize::MAX, 0.0, distance);
                }
            }
        }
        self.base.graph
    }
}
