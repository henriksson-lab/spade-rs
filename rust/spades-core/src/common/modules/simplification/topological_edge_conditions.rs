// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::core::basic_graph_stats::cumulative_length;
use crate::common::assembly_graph::core::directions::{
    AbstractDirection, BackwardDirection, ForwardDirection,
};
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::graph_support::basic_edge_conditions::EdgeCondition;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::path_finders::{
    PathFinder, PlausiblePathFinder, UniquePathFinder,
};

pub struct PathLengthLowerBound<P> {
    path_finder: P,
    min_length: usize,
}

impl<P: PathFinder<PositionGraph>> PathLengthLowerBound<P> {
    pub fn new(path_finder: P, min_length: usize) -> Self {
        Self {
            path_finder,
            min_length,
        }
    }

    fn cumulative_path_length(
        &self,
        edge: EdgeId,
        direction: &dyn AbstractDirection<PositionGraph>,
    ) -> usize {
        cumulative_length(direction.graph(), &self.path_finder.find(edge, direction))
    }
}

impl<P: PathFinder<PositionGraph>> EdgeCondition for PathLengthLowerBound<P> {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let forward = self.cumulative_path_length(edge, &ForwardDirection::new(graph));
        let backward = self.cumulative_path_length(edge, &BackwardDirection::new(graph));
        assert!(forward == graph.edge_length(edge) || backward == graph.edge_length(edge));
        forward.max(backward) >= self.min_length
    }
}

pub fn make_path_length_lower_bound<P: PathFinder<PositionGraph>>(
    path_finder: P,
    min_length: usize,
) -> PathLengthLowerBound<P> {
    PathLengthLowerBound::new(path_finder, min_length)
}

pub fn unique_path_length_lower_bound(min_length: usize) -> PathLengthLowerBound<UniquePathFinder> {
    make_path_length_lower_bound(UniquePathFinder, min_length)
}

pub fn unique_incoming_path_length_lower_bound(
    min_length: usize,
) -> impl Fn(&PositionGraph, EdgeId) -> bool + Sync {
    let path_bound = unique_path_length_lower_bound(min_length);
    move |graph, edge| {
        let vertex = graph.edge_start(edge);
        graph.check_unique_incoming_edge(vertex)
            && path_bound.check(graph, graph.get_unique_incoming_edge(vertex))
    }
}

pub trait UniquenessPlausabilityCondition {
    fn check_uniqueness(&self, graph: &PositionGraph, edge: EdgeId, forward: bool) -> bool;

    fn check_plausibility(&self, graph: &PositionGraph, edge: EdgeId, forward: bool) -> bool;

    fn single_unique(&self, graph: &PositionGraph, edges: &[EdgeId], forward: bool) -> bool {
        let &[edge] = edges else {
            return false;
        };
        self.check_uniqueness(graph, edge, forward)
    }

    fn exist_plausible(
        &self,
        graph: &PositionGraph,
        initial: EdgeId,
        edges: &[EdgeId],
        forward: bool,
    ) -> bool {
        edges
            .iter()
            .any(|&edge| edge != initial && self.check_plausibility(graph, edge, forward))
    }

    fn check_direction(
        &self,
        edge: EdgeId,
        direction: &dyn AbstractDirection<PositionGraph>,
    ) -> bool {
        let start = direction.edge_start(edge);
        let forward = direction.is_forward();
        self.single_unique(
            direction.graph(),
            &direction.incoming_edges(start),
            !forward,
        ) && self.exist_plausible(
            direction.graph(),
            edge,
            &direction.outgoing_edges(start),
            forward,
        )
    }

    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.check_direction(edge, &ForwardDirection::new(graph))
            || self.check_direction(edge, &BackwardDirection::new(graph))
    }
}

pub struct PredicateUniquenessPlausabilityCondition<U, P> {
    uniqueness_condition: U,
    plausibility_condition: P,
}

impl<U, P> PredicateUniquenessPlausabilityCondition<U, P> {
    pub fn new(uniqueness_condition: U, plausibility_condition: P) -> Self {
        Self {
            uniqueness_condition,
            plausibility_condition,
        }
    }
}

impl<U: EdgeCondition, P: EdgeCondition> UniquenessPlausabilityCondition
    for PredicateUniquenessPlausabilityCondition<U, P>
{
    fn check_uniqueness(&self, graph: &PositionGraph, edge: EdgeId, _forward: bool) -> bool {
        self.uniqueness_condition.check(graph, edge)
    }

    fn check_plausibility(&self, graph: &PositionGraph, edge: EdgeId, _forward: bool) -> bool {
        self.plausibility_condition.check(graph, edge)
    }
}

impl<U: EdgeCondition, P: EdgeCondition> EdgeCondition
    for PredicateUniquenessPlausabilityCondition<U, P>
{
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        UniquenessPlausabilityCondition::check(self, graph, edge)
    }
}

pub struct DefaultUniquenessPlausabilityCondition(
    PredicateUniquenessPlausabilityCondition<
        PathLengthLowerBound<UniquePathFinder>,
        PathLengthLowerBound<PlausiblePathFinder>,
    >,
);

impl DefaultUniquenessPlausabilityCondition {
    pub fn new(uniqueness_length: usize, plausibility_length: usize) -> Self {
        Self(PredicateUniquenessPlausabilityCondition::new(
            unique_path_length_lower_bound(uniqueness_length),
            make_path_length_lower_bound(
                PlausiblePathFinder::new(plausibility_length.wrapping_mul(2)),
                plausibility_length,
            ),
        ))
    }
}

impl EdgeCondition for DefaultUniquenessPlausabilityCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        EdgeCondition::check(&self.0, graph, edge)
    }
}

pub struct MultiplicityCounter {
    uniqueness_length: usize,
    max_depth: usize,
}

impl MultiplicityCounter {
    pub fn new(uniqueness_length: usize, max_depth: usize) -> Self {
        Self {
            uniqueness_length,
            max_depth,
        }
    }

    fn search(
        &self,
        graph: &PositionGraph,
        vertex: VertexId,
        start: VertexId,
        edge: EdgeId,
        depth: usize,
        visited: &mut BTreeSet<VertexId>,
        result: &mut (usize, usize),
    ) -> bool {
        if depth > self.max_depth {
            return false;
        }
        if !visited.insert(vertex) {
            return true;
        }
        if graph.is_dead_start(vertex) || graph.is_dead_end(vertex) {
            return false;
        }
        for outgoing in graph.outgoing_edges(vertex) {
            if outgoing == edge {
                if vertex != start {
                    return false;
                }
            } else if graph.edge_length(outgoing) >= self.uniqueness_length {
                result.1 += 1;
            } else if !self.search(
                graph,
                graph.edge_end(outgoing),
                start,
                edge,
                depth + 1,
                visited,
                result,
            ) {
                return false;
            }
        }
        for incoming in graph.incoming_edges(vertex) {
            if incoming == edge {
                if vertex != start {
                    return false;
                }
            } else if graph.edge_length(incoming) >= self.uniqueness_length {
                result.0 += 1;
            } else if !self.search(
                graph,
                graph.edge_start(incoming),
                start,
                edge,
                depth + 1,
                visited,
                result,
            ) {
                return false;
            }
        }
        true
    }

    pub fn count(&self, graph: &PositionGraph, edge: EdgeId, start: VertexId) -> usize {
        let mut result = (0, 0);
        let mut visited = BTreeSet::new();
        if !self.search(graph, start, start, edge, 0, &mut visited, &mut result) {
            return usize::MAX;
        }
        let (incoming, outgoing) = result;
        if graph.edge_start(edge) == start {
            incoming.checked_sub(outgoing).unwrap_or(usize::MAX)
        } else {
            outgoing.checked_sub(incoming).unwrap_or(usize::MAX)
        }
    }
}

pub struct MultiplicityCountingCondition<P> {
    multiplicity_counter: MultiplicityCounter,
    plausibility_condition: P,
}

impl<P: EdgeCondition> MultiplicityCountingCondition<P> {
    pub fn new(uniqueness_length: usize, plausibility_condition: P) -> Self {
        Self {
            multiplicity_counter: MultiplicityCounter::new(uniqueness_length, 8),
            plausibility_condition,
        }
    }
}

impl<P: EdgeCondition> UniquenessPlausabilityCondition for MultiplicityCountingCondition<P> {
    fn check_uniqueness(&self, graph: &PositionGraph, edge: EdgeId, forward: bool) -> bool {
        let start = if forward {
            graph.edge_end(edge)
        } else {
            graph.edge_start(edge)
        };
        self.multiplicity_counter.count(graph, edge, start) <= 1
    }

    fn check_plausibility(&self, graph: &PositionGraph, edge: EdgeId, _forward: bool) -> bool {
        self.plausibility_condition.check(graph, edge)
    }
}

impl<P: EdgeCondition> EdgeCondition for MultiplicityCountingCondition<P> {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        UniquenessPlausabilityCondition::check(self, graph, edge)
    }
}
