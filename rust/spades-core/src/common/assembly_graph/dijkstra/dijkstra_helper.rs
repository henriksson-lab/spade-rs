// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashSet;

use super::dijkstra_algorithm::Dijkstra;
use super::dijkstra_settings::{ComposedDijkstraSettings, CountingDijkstraSettings};
use super::length_calculator::{
    BoundedEdgeLenCalculator, ComponentLenCalculator, LengthCalculator,
    PathIgnoringLengthCalculator,
};
use super::neighbours_iterator::{
    BackwardNeighbourIteratorFactory, ForwardNeighbourIteratorFactory,
    UnorientedNeighbourIteratorFactory,
};
use super::vertex_process_checker::{
    BoundProcessChecker, BoundedVertexTargetedProcessChecker, VertexProcessChecker,
    ZeroLengthProcessChecker,
};
use super::vertex_put_checker::{
    AndPutChecker, BoundPutChecker, CoveragePutChecker, EdgeComponentPutChecker,
    ForbiddenEdgesPutChecker, LengthPutChecker, SubgraphPutChecker, VertexPutChecker,
};
use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};

pub type UnorientedDijkstra<'a, G> = Dijkstra<
    'a,
    G,
    ComposedDijkstraSettings<
        LengthCalculator,
        VertexProcessChecker,
        VertexPutChecker,
        UnorientedNeighbourIteratorFactory,
    >,
>;

pub type BackwardDijkstra<'a, G> = Dijkstra<
    'a,
    G,
    ComposedDijkstraSettings<
        LengthCalculator,
        VertexProcessChecker,
        VertexPutChecker,
        BackwardNeighbourIteratorFactory,
    >,
>;

pub type BoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    BoundPutChecker,
    ForwardNeighbourIteratorFactory,
>;
pub type BoundedDijkstraGeneric<'a, G, const ENABLE_TRACEBACK: bool = false> =
    Dijkstra<'a, G, BoundedDijkstraSettings, ENABLE_TRACEBACK>;
pub type BoundedDijkstra<'a, G> = BoundedDijkstraGeneric<'a, G, false>;
pub type BoundedDijkstraWithTraceback<'a, G> = BoundedDijkstraGeneric<'a, G, true>;

fn bounded_settings(length_bound: usize) -> BoundedDijkstraSettings {
    ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(length_bound),
        BoundPutChecker::new(length_bound),
        ForwardNeighbourIteratorFactory,
    )
}

pub fn create_bounded_dijkstra<G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    length_bound: usize,
    max_vertex_number: usize,
) -> BoundedDijkstra<'_, G> {
    Dijkstra::new(graph, bounded_settings(length_bound), max_vertex_number)
}

pub fn create_bounded_dijkstra_with_traceback<
    G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>,
>(
    graph: &G,
    length_bound: usize,
    max_vertex_number: usize,
) -> BoundedDijkstraWithTraceback<'_, G> {
    Dijkstra::new(graph, bounded_settings(length_bound), max_vertex_number)
}

pub type EdgeBoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    VertexPutChecker,
    ForwardNeighbourIteratorFactory,
>;
pub type EdgeBoundedDijkstra<'a, G> = Dijkstra<'a, G, EdgeBoundedDijkstraSettings>;

pub fn create_edge_bounded_dijkstra<G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    length_bound: usize,
    max_vertex_number: usize,
) -> EdgeBoundedDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(length_bound),
        VertexPutChecker,
        ForwardNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type BackwardBoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    BoundPutChecker,
    BackwardNeighbourIteratorFactory,
>;
pub type BackwardBoundedDijkstra<'a, G> = Dijkstra<'a, G, BackwardBoundedDijkstraSettings>;

pub fn create_backward_bounded_dijkstra<
    G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>,
>(
    graph: &G,
    bound: usize,
    max_vertex_number: usize,
) -> BackwardBoundedDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(bound),
        BoundPutChecker::new(bound),
        BackwardNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type UnorientedBoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    BoundPutChecker,
    UnorientedNeighbourIteratorFactory,
>;
pub type UnorientedBoundedDijkstra<'a, G> = Dijkstra<'a, G, UnorientedBoundedDijkstraSettings>;

pub fn create_unoriented_bounded_dijkstra<
    G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>,
>(
    graph: &G,
    bound: usize,
    max_vertex_number: usize,
) -> UnorientedBoundedDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(bound),
        BoundPutChecker::new(bound),
        UnorientedNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type BackwardEdgeBoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    VertexPutChecker,
    BackwardNeighbourIteratorFactory,
>;
pub type BackwardEdgeBoundedDijkstra<'a, G> = Dijkstra<'a, G, BackwardEdgeBoundedDijkstraSettings>;

pub fn create_backward_edge_bounded_dijkstra<
    G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>,
>(
    graph: &G,
    bound: usize,
    max_vertex_number: usize,
) -> BackwardEdgeBoundedDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(bound),
        VertexPutChecker,
        BackwardNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type ComponentFinder<'a, G> = Dijkstra<
    'a,
    G,
    ComposedDijkstraSettings<
        LengthCalculator,
        VertexProcessChecker,
        EdgeComponentPutChecker<'a>,
        UnorientedNeighbourIteratorFactory,
    >,
>;
pub type NeighbourhoodFinder<'a, G> = Dijkstra<
    'a,
    G,
    ComposedDijkstraSettings<
        ComponentLenCalculator<'a>,
        BoundProcessChecker,
        VertexPutChecker,
        UnorientedNeighbourIteratorFactory,
    >,
>;
pub type SubgraphDijkstra<'a, G> = Dijkstra<
    'a,
    G,
    ComposedDijkstraSettings<
        LengthCalculator,
        VertexProcessChecker,
        SubgraphPutChecker<'a>,
        UnorientedNeighbourIteratorFactory,
    >,
>;

pub type PathIgnoringDijkstraSettings = ComposedDijkstraSettings<
    PathIgnoringLengthCalculator,
    BoundProcessChecker,
    BoundPutChecker,
    ForwardNeighbourIteratorFactory,
>;

pub type ShortEdgeDijkstraSettings = ComposedDijkstraSettings<
    BoundedEdgeLenCalculator,
    ZeroLengthProcessChecker,
    VertexPutChecker,
    UnorientedNeighbourIteratorFactory,
>;
pub type ShortEdgeDijkstra<'a, G> = Dijkstra<'a, G, ShortEdgeDijkstraSettings>;

pub fn create_short_edge_dijkstra<G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    edge_length_bound: usize,
    max_vertex_number: usize,
) -> ShortEdgeDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        BoundedEdgeLenCalculator::new(edge_length_bound),
        ZeroLengthProcessChecker,
        VertexPutChecker,
        UnorientedNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type UnorientCountingDijkstraSettings =
    CountingDijkstraSettings<UnorientedNeighbourIteratorFactory>;
pub type CountingDijkstra<'a, G> = Dijkstra<'a, G, UnorientCountingDijkstraSettings>;

pub fn create_counting_dijkstra<G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &G,
    max_size: usize,
    edge_length_bound: usize,
    max_vertex_number: usize,
) -> CountingDijkstra<'_, G> {
    let settings = CountingDijkstraSettings::new(
        UnorientedNeighbourIteratorFactory,
        max_size,
        edge_length_bound,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type TargetedBoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundedVertexTargetedProcessChecker,
    BoundPutChecker,
    ForwardNeighbourIteratorFactory,
>;
pub type TargetedBoundedDijkstra<'a, G> = Dijkstra<'a, G, TargetedBoundedDijkstraSettings>;

pub fn create_targeted_bounded_dijkstra<
    G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>,
>(
    graph: &G,
    target_vertex: VertexId,
    bound: usize,
    max_vertex_number: usize,
) -> TargetedBoundedDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundedVertexTargetedProcessChecker::new(target_vertex, bound),
        BoundPutChecker::new(bound),
        ForwardNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type CoverageBoundedDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    CoveragePutChecker,
    ForwardNeighbourIteratorFactory,
>;
pub type CoverageBoundedDijkstra<'a, G> = Dijkstra<'a, G, CoverageBoundedDijkstraSettings>;

pub fn create_coverage_bounded_dijkstra<
    G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>,
>(
    graph: &G,
    length_bound: usize,
    min_coverage: f64,
    max_vertex_number: usize,
) -> CoverageBoundedDijkstra<'_, G> {
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(length_bound),
        CoveragePutChecker::new(min_coverage, length_bound),
        ForwardNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}

pub type DilationTuple = (ForbiddenEdgesPutChecker, LengthPutChecker, BoundPutChecker);
pub type DilationDijkstraSettings = ComposedDijkstraSettings<
    LengthCalculator,
    BoundProcessChecker,
    AndPutChecker<DilationTuple>,
    ForwardNeighbourIteratorFactory,
>;
pub type DilationDijkstra<'a, G> = Dijkstra<'a, G, DilationDijkstraSettings>;

pub fn create_dilation_dijkstra<'a, G: GraphStatistics<VertexId = VertexId, EdgeId = EdgeId>>(
    graph: &'a G,
    forbidden_edges: &HashSet<EdgeId>,
    length_threshold: usize,
    distance_bound: usize,
    max_vertex_number: usize,
) -> DilationDijkstra<'a, G> {
    let put_checkers = (
        ForbiddenEdgesPutChecker::new(forbidden_edges),
        LengthPutChecker::new(length_threshold),
        BoundPutChecker::new(distance_bound),
    );
    let settings = ComposedDijkstraSettings::new(
        LengthCalculator,
        BoundProcessChecker::new(distance_bound),
        AndPutChecker::new(put_checkers),
        ForwardNeighbourIteratorFactory,
    );
    Dijkstra::new(graph, settings, max_vertex_number)
}
