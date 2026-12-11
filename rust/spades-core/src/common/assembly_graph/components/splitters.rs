// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cell::RefCell;
use std::collections::BTreeSet;
use std::iter::Peekable;
use std::ops::Bound::{Excluded, Unbounded};

use super::component_filters::GraphComponentFilter;
use super::graph_component::{ComponentGraph, GraphComponent};
use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::dijkstra::dijkstra_helper::{
    create_counting_dijkstra, create_short_edge_dijkstra,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::math::xmath;

pub trait JsIterator<T> {
    fn next(&mut self) -> T;
    fn has_next(&mut self) -> bool;
}

pub trait GraphSplitter<'a, G: ComponentGraph + 'a>: JsIterator<GraphComponent<'a, G>> {
    fn graph(&self) -> &'a G;
}

pub struct PrecountedComponentSplitter<'a, G: ComponentGraph> {
    component: GraphComponent<'a, G>,
}

impl<'a, G: ComponentGraph> PrecountedComponentSplitter<'a, G> {
    pub fn new(component: GraphComponent<'a, G>) -> Self {
        Self { component }
    }

    pub fn from_vertices(graph: &'a G, vertices: impl IntoIterator<Item = VertexId>) -> Self {
        Self::new(GraphComponent::from_vertices(graph, vertices, false, ""))
    }
}

impl<'a, G: ComponentGraph> JsIterator<GraphComponent<'a, G>>
    for PrecountedComponentSplitter<'a, G>
{
    fn next(&mut self) -> GraphComponent<'a, G> {
        self.component.clone()
    }

    fn has_next(&mut self) -> bool {
        false
    }
}

impl<'a, G: ComponentGraph> GraphSplitter<'a, G> for PrecountedComponentSplitter<'a, G> {
    fn graph(&self) -> &'a G {
        self.component.g()
    }
}

pub trait RelaxingIterator<T>: JsIterator<T> {
    fn relax(&mut self, element: T);
    fn relax_all(&mut self, elements: impl IntoIterator<Item = T>);
}

pub struct RangeIterator<I: Iterator> {
    current: Peekable<I>,
    relaxed: BTreeSet<I::Item>,
}

impl<I: Iterator> RangeIterator<I> {
    pub fn new(values: I) -> Self {
        Self {
            current: values.peekable(),
            relaxed: BTreeSet::new(),
        }
    }
}

impl<I: Iterator<Item: Ord>> JsIterator<I::Item> for RangeIterator<I> {
    fn next(&mut self) -> I::Item {
        assert!(self.has_next(), "component iterator is exhausted");
        self.current
            .next()
            .expect("next component iterator element")
    }

    fn has_next(&mut self) -> bool {
        while self
            .current
            .peek()
            .is_some_and(|element| self.relaxed.contains(element))
        {
            self.current.next();
        }
        self.current.peek().is_some()
    }
}

impl<I: Iterator<Item: Ord>> RelaxingIterator<I::Item> for RangeIterator<I> {
    fn relax(&mut self, element: I::Item) {
        self.relaxed.insert(element);
    }

    fn relax_all(&mut self, elements: impl IntoIterator<Item = I::Item>) {
        self.relaxed.extend(elements);
    }
}

pub type CollectionIterator<I> = RangeIterator<I>;

pub struct PathIterator {
    path: Vec<VertexId>,
    current: usize,
}

impl PathIterator {
    pub fn new(graph: &impl ComponentGraph, path: &[EdgeId]) -> Self {
        Self {
            path: Self::extract_vertices(graph, path),
            current: 0,
        }
    }

    fn extract_vertices(graph: &impl ComponentGraph, path: &[EdgeId]) -> Vec<VertexId> {
        let mut result = Vec::new();
        for (i, &edge) in path.iter().enumerate() {
            if i == 0 || edge != path[i - 1] {
                result.extend([graph.edge_start(edge), graph.edge_end(edge)]);
            }
        }
        result
    }
}

impl JsIterator<VertexId> for PathIterator {
    fn next(&mut self) -> VertexId {
        assert!(self.has_next(), "path iterator is exhausted");
        let vertex = self.path[self.current];
        self.relax(vertex);
        vertex
    }

    fn has_next(&mut self) -> bool {
        self.current < self.path.len()
    }
}

impl RelaxingIterator<VertexId> for PathIterator {
    fn relax(&mut self, vertex: VertexId) {
        self.relax_all([vertex]);
    }

    fn relax_all(&mut self, vertices: impl IntoIterator<Item = VertexId>) {
        let to_relax: BTreeSet<_> = vertices.into_iter().collect();
        while self
            .path
            .get(self.current)
            .is_some_and(|vertex| to_relax.contains(vertex))
        {
            self.current += 1;
        }
    }
}

pub trait AbstractNeighbourhoodFinder<'a, G: ComponentGraph> {
    fn graph(&self) -> &'a G;
    fn find(&self, vertex: VertexId) -> GraphComponent<'a, G>;
    fn inner_vertices(&self, component: &GraphComponent<'_, G>) -> Vec<VertexId>;
}

pub struct ComponentCloser<'a, G> {
    graph: &'a G,
    edge_length_bound: usize,
}

impl<'a, G: ComponentGraph + GraphStatistics> ComponentCloser<'a, G> {
    pub fn new(graph: &'a G, edge_length_bound: usize) -> Self {
        Self {
            graph,
            edge_length_bound,
        }
    }

    pub fn close_vertices(&self, vertices: &mut BTreeSet<VertexId>) {
        let mut additional_vertices = BTreeSet::new();
        for &vertex in vertices.iter() {
            for edge in self.graph.out_edges(vertex) {
                if self.graph.length(edge) >= self.edge_length_bound {
                    additional_vertices.insert(self.graph.edge_end(edge));
                }
            }
            for edge in self.graph.in_edges(vertex) {
                if self.graph.length(edge) >= self.edge_length_bound {
                    additional_vertices.insert(self.graph.edge_start(edge));
                }
            }
        }
        vertices.extend(additional_vertices);
    }

    pub fn close_component(&self, component: &GraphComponent<'_, G>) -> GraphComponent<'a, G> {
        let mut vertices = component.vertices().clone();
        self.close_vertices(&mut vertices);
        GraphComponent::from_vertices(self.graph, vertices, false, "")
    }
}

struct CoverageBoundedDfs<'a, G> {
    graph: &'a G,
    coverage_bound: f64,
    edge_limit: usize,
    edge_summary_length_limit: usize,
}

impl<'a, G: ComponentGraph + GraphStatistics> CoverageBoundedDfs<'a, G> {
    fn new(graph: &'a G, coverage_bound: f64, edge_summary_length_limit: usize) -> Self {
        Self {
            graph,
            coverage_bound,
            edge_limit: 500,
            edge_summary_length_limit,
        }
    }

    fn search(&self, vertex: VertexId, stop_at_limit: bool) -> (BTreeSet<EdgeId>, usize) {
        let mut visited = BTreeSet::new();
        let mut length: usize = 0;
        let mut pending: Vec<_> = self
            .graph
            .out_edges(vertex)
            .chain(self.graph.in_edges(vertex))
            .collect();
        pending.reverse();

        while let Some(edge) = pending.pop() {
            if length > self.edge_summary_length_limit
                || (stop_at_limit && length == self.edge_summary_length_limit)
                || visited.len() > self.edge_limit
            {
                break;
            }
            if xmath::ls(self.graph.coverage(edge), self.coverage_bound) || visited.contains(&edge)
            {
                continue;
            }

            length = length.wrapping_add(self.graph.length(edge));
            visited.insert(edge);
            visited.insert(self.graph.conjugate_edge(edge));

            let start = pending.len();
            for vertex in [self.graph.edge_end(edge), self.graph.edge_start(edge)] {
                pending.extend(self.graph.in_edges(vertex));
                pending.extend(self.graph.out_edges(vertex));
            }
            pending[start..].reverse();
        }

        (visited, length)
    }

    fn find(&self, vertex: VertexId) -> BTreeSet<EdgeId> {
        self.search(vertex, false).0
    }

    fn fill(&self, vertex: VertexId) -> usize {
        self.search(vertex, true).1
    }
}

pub struct HighCoverageComponentFinder<'a, G> {
    dfs_helper: CoverageBoundedDfs<'a, G>,
}

impl<'a, G: ComponentGraph + GraphStatistics> HighCoverageComponentFinder<'a, G> {
    pub fn new(graph: &'a G, coverage_bound: f64, edge_summary_limit: usize) -> Self {
        Self {
            dfs_helper: CoverageBoundedDfs::new(graph, coverage_bound, edge_summary_limit),
        }
    }

    pub fn cumulative_edge_length(&self, vertex: VertexId) -> usize {
        self.dfs_helper.fill(vertex)
    }
}

impl<'a, G: ComponentGraph + GraphStatistics> AbstractNeighbourhoodFinder<'a, G>
    for HighCoverageComponentFinder<'a, G>
{
    fn graph(&self) -> &'a G {
        self.dfs_helper.graph
    }

    fn find(&self, vertex: VertexId) -> GraphComponent<'a, G> {
        GraphComponent::from_edges(self.graph(), self.dfs_helper.find(vertex), false, "")
    }

    fn inner_vertices(&self, component: &GraphComponent<'_, G>) -> Vec<VertexId> {
        component.vertex_iter().collect()
    }
}

pub struct ReliableNeighbourhoodFinder<'a, G> {
    graph: &'a G,
    pub edge_length_bound: usize,
    pub max_size: usize,
}

impl<'a, G: ComponentGraph + GraphStatistics> ReliableNeighbourhoodFinder<'a, G> {
    pub const DEFAULT_EDGE_LENGTH_BOUND: usize = 500;
    pub const DEFAULT_MAX_SIZE: usize = 100;

    pub fn new(graph: &'a G, edge_length_bound: usize, max_size: usize) -> Self {
        Self {
            graph,
            edge_length_bound,
            max_size,
        }
    }

    fn find_neighbours(&self, mut vertices: BTreeSet<VertexId>) -> BTreeSet<VertexId> {
        let mut current = vertices.first().copied();
        while let Some(vertex) = current {
            for edge in self
                .graph
                .in_edges(vertex)
                .chain(self.graph.out_edges(vertex))
            {
                if self.graph.length(edge) <= self.edge_length_bound {
                    vertices.insert(self.graph.edge_end(edge));
                    vertices.insert(self.graph.edge_start(edge));
                }
            }
            current = vertices
                .range((Excluded(vertex), Unbounded))
                .next()
                .copied();
        }
        vertices
    }

    fn find_neighbours_within(
        &self,
        mut vertices: BTreeSet<VertexId>,
        radius: usize,
    ) -> BTreeSet<VertexId> {
        for _ in 0..radius {
            vertices = self.find_neighbours(vertices);
        }
        vertices
    }

    fn find_border(component: &GraphComponent<'_, G>) -> BTreeSet<VertexId> {
        component
            .entrances()
            .union(component.exits())
            .copied()
            .collect()
    }
}

impl<'a, G: ComponentGraph + GraphStatistics> AbstractNeighbourhoodFinder<'a, G>
    for ReliableNeighbourhoodFinder<'a, G>
{
    fn graph(&self) -> &'a G {
        self.graph
    }

    fn find(&self, vertex: VertexId) -> GraphComponent<'a, G> {
        let mut dijkstra = create_counting_dijkstra(
            self.graph,
            self.max_size,
            self.edge_length_bound,
            usize::MAX,
        );
        dijkstra.run(vertex);
        let mut vertices = dijkstra.reached_vertices().into_iter().collect();
        ComponentCloser::new(self.graph, self.edge_length_bound).close_vertices(&mut vertices);
        GraphComponent::from_vertices(self.graph, vertices, false, "")
    }

    fn inner_vertices(&self, component: &GraphComponent<'_, G>) -> Vec<VertexId> {
        let border = self.find_neighbours_within(Self::find_border(component), 2);
        component.vertices().difference(&border).copied().collect()
    }
}

pub struct PathNeighbourhoodFinder<'a, G> {
    graph: &'a G,
    pub path_edges: BTreeSet<EdgeId>,
    pub edge_length_bound: usize,
    pub max_size: usize,
    pub max_depth: usize,
    last_inner: RefCell<BTreeSet<VertexId>>,
}

impl<'a, G: ComponentGraph + GraphStatistics> PathNeighbourhoodFinder<'a, G> {
    pub const DEFAULT_EDGE_LENGTH_BOUND: usize = 500;
    pub const DEFAULT_MAX_DEPTH: usize = 2;
    pub const DEFAULT_MAX_SIZE: usize = 20;

    pub fn new(
        graph: &'a G,
        path: &[EdgeId],
        edge_length_bound: usize,
        max_size: usize,
        max_depth: usize,
    ) -> Self {
        Self {
            graph,
            path_edges: path.iter().copied().collect(),
            edge_length_bound,
            max_size,
            max_depth,
            last_inner: RefCell::default(),
        }
    }

    fn other_end(&self, edge: EdgeId, vertex: VertexId) -> VertexId {
        if self.graph.edge_start(edge) == vertex {
            self.graph.edge_end(edge)
        } else {
            self.graph.edge_start(edge)
        }
    }

    fn go(
        &self,
        vertex: VertexId,
        current_depth: usize,
        grey: &mut BTreeSet<VertexId>,
        black: &mut BTreeSet<VertexId>,
    ) -> bool {
        if current_depth >= self.max_depth {
            return true;
        }
        if grey.len() >= self.max_size {
            return false;
        }
        grey.insert(vertex);

        let mut incident_path = Vec::new();
        let mut incident_non_path = Vec::new();
        for edge in self
            .graph
            .in_edges(vertex)
            .chain(self.graph.out_edges(vertex))
        {
            if self.path_edges.contains(&edge) {
                if self.graph.edge_start(edge) == vertex {
                    incident_path.push(edge);
                }
            } else {
                incident_non_path.push(edge);
            }
        }

        for edge in incident_non_path {
            if self.graph.length(edge) <= self.edge_length_bound
                && !self.go(self.other_end(edge, vertex), current_depth + 1, grey, black)
            {
                return false;
            }
        }
        black.insert(vertex);

        for edge in incident_path {
            let next = self.other_end(edge, vertex);
            if !grey.contains(&next) && !self.go(next, 0, grey, black) {
                return false;
            }
        }
        true
    }
}

impl<'a, G: ComponentGraph + GraphStatistics> AbstractNeighbourhoodFinder<'a, G>
    for PathNeighbourhoodFinder<'a, G>
{
    fn graph(&self) -> &'a G {
        self.graph
    }

    fn find(&self, vertex: VertexId) -> GraphComponent<'a, G> {
        let mut grey = BTreeSet::new();
        let mut black = BTreeSet::new();
        self.go(vertex, 0, &mut grey, &mut black);
        black.insert(vertex);
        self.last_inner.replace(black);
        ComponentCloser::new(self.graph, 0).close_vertices(&mut grey);
        GraphComponent::from_vertices(self.graph, grey, false, "")
    }

    fn inner_vertices(&self, _component: &GraphComponent<'_, G>) -> Vec<VertexId> {
        self.last_inner.borrow().iter().copied().collect()
    }
}

pub struct ShortEdgeComponentFinder<'a, G> {
    graph: &'a G,
    pub edge_length_bound: usize,
}

impl<'a, G: ComponentGraph + GraphStatistics> ShortEdgeComponentFinder<'a, G> {
    pub const DEFAULT_EDGE_LENGTH_BOUND: usize = 100;

    pub fn new(graph: &'a G, edge_length_bound: usize) -> Self {
        Self {
            graph,
            edge_length_bound,
        }
    }
}

impl<'a, G: ComponentGraph + GraphStatistics> AbstractNeighbourhoodFinder<'a, G>
    for ShortEdgeComponentFinder<'a, G>
{
    fn graph(&self) -> &'a G {
        self.graph
    }

    fn find(&self, vertex: VertexId) -> GraphComponent<'a, G> {
        let mut dijkstra =
            create_short_edge_dijkstra(self.graph, self.edge_length_bound, usize::MAX);
        dijkstra.run(vertex);
        let reached = dijkstra
            .reached()
            .filter_map(|(vertex, dist)| (dist == 0).then_some(vertex));
        GraphComponent::from_vertices(self.graph, reached, false, "")
    }

    fn inner_vertices(&self, component: &GraphComponent<'_, G>) -> Vec<VertexId> {
        component.vertex_iter().collect()
    }
}

/// Short-edge components in vertex-ID order, reading the current graph on each step.
pub struct LongEdgesExclusiveSplitter {
    edge_length_bound: usize,
    skipped_vertices: BTreeSet<VertexId>,
    next_id: u64,
}

impl LongEdgesExclusiveSplitter {
    pub fn next<'a>(
        &mut self,
        graph: &'a PositionGraph,
    ) -> Option<GraphComponent<'a, PositionGraph>> {
        let start = graph
            .vertices_from(VertexId::new(self.next_id))
            .find(|vertex| !self.skipped_vertices.contains(vertex))?;
        self.next_id = start.int_id() + 1;
        let finder = ShortEdgeComponentFinder::new(graph, self.edge_length_bound);
        let component = finder.find(start);
        self.skipped_vertices
            .extend(finder.inner_vertices(&component));
        self.skipped_vertices.insert(start);
        Some(component)
    }
}

pub fn long_edges_exclusive_splitter(edge_length_bound: usize) -> LongEdgesExclusiveSplitter {
    LongEdgesExclusiveSplitter {
        edge_length_bound,
        skipped_vertices: BTreeSet::new(),
        next_id: 0,
    }
}

pub struct FilteringSplitterWrapper<'a, G: ComponentGraph, I, F> {
    inner: I,
    checker: F,
    next: Option<GraphComponent<'a, G>>,
}

impl<'a, G: ComponentGraph, I, F> FilteringSplitterWrapper<'a, G, I, F> {
    pub fn new(inner: I, checker: F) -> Self {
        Self {
            inner,
            checker,
            next: None,
        }
    }
}

impl<'a, G, I, F> JsIterator<GraphComponent<'a, G>> for FilteringSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    fn next(&mut self) -> GraphComponent<'a, G> {
        assert!(self.has_next(), "component splitter is exhausted");
        self.next.take().expect("next accepted graph component")
    }

    fn has_next(&mut self) -> bool {
        while self.next.is_none() && self.inner.has_next() {
            let component = self.inner.next();
            if self.checker.check(&component) {
                self.next = Some(component);
            }
        }
        self.next.is_some()
    }
}

impl<'a, G, I, F> GraphSplitter<'a, G> for FilteringSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    fn graph(&self) -> &'a G {
        self.inner.graph()
    }
}

pub struct CollectingSplitterWrapper<'a, G: ComponentGraph, I, F> {
    inner: I,
    checker: F,
    next: Option<GraphComponent<'a, G>>,
    filtered: BTreeSet<VertexId>,
}

impl<'a, G: ComponentGraph, I, F> CollectingSplitterWrapper<'a, G, I, F> {
    pub fn new(inner: I, checker: F) -> Self {
        Self {
            inner,
            checker,
            next: None,
            filtered: BTreeSet::new(),
        }
    }
}

impl<'a, G, I, F> JsIterator<GraphComponent<'a, G>> for CollectingSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    fn next(&mut self) -> GraphComponent<'a, G> {
        assert!(self.has_next(), "component splitter is exhausted");
        if let Some(component) = self.next.take() {
            return component;
        }
        GraphComponent::from_vertices(
            self.inner.graph(),
            std::mem::take(&mut self.filtered),
            false,
            "filtered",
        )
    }

    fn has_next(&mut self) -> bool {
        while self.next.is_none() && self.inner.has_next() {
            let component = self.inner.next();
            if self.checker.check(&component) {
                self.next = Some(component);
            } else {
                self.filtered.extend(component.vertex_iter());
            }
        }
        self.next.is_some() || !self.filtered.is_empty()
    }
}

impl<'a, G, I, F> GraphSplitter<'a, G> for CollectingSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    fn graph(&self) -> &'a G {
        self.inner.graph()
    }
}

pub struct CondensingSplitterWrapper<'a, G: ComponentGraph, I, F> {
    inner: I,
    checker: F,
    next: Option<GraphComponent<'a, G>>,
}

impl<'a, G, I, F> CondensingSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    pub fn new(inner: I, checker: F) -> Self {
        Self {
            inner,
            checker,
            next: None,
        }
    }

    fn cut_name(name: String, max_length: usize) -> String {
        assert!(max_length >= 7);
        if name.len() <= max_length {
            return name;
        }
        let half = (max_length - 5) / 2;
        let start = name.floor_char_boundary(half);
        let end = name.ceil_char_boundary(name.len() - half);
        format!("{}.....{}", &name[..start], &name[end..])
    }

    fn construct_component(&mut self) -> GraphComponent<'a, G> {
        let first = self.inner.next();
        if self.checker.check(&first) {
            return first;
        }
        let mut vertices = first.vertices().clone();
        let mut name = first.name().to_owned();
        for _ in 0..10 {
            if !self.inner.has_next() {
                break;
            }
            let component = self.inner.next();
            if self.checker.check(&component) {
                assert!(self.next.is_none());
                self.next = Some(component);
                break;
            }

            vertices.extend(component.vertex_iter());
            if !component.name().is_empty() {
                name.push(';');
                name.push_str(component.name());
            }
        }
        GraphComponent::from_vertices(
            self.inner.graph(),
            vertices,
            false,
            Self::cut_name(name, 60),
        )
    }
}

impl<'a, G, I, F> JsIterator<GraphComponent<'a, G>> for CondensingSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    fn next(&mut self) -> GraphComponent<'a, G> {
        assert!(self.has_next(), "component splitter is exhausted");
        self.next
            .take()
            .unwrap_or_else(|| self.construct_component())
    }

    fn has_next(&mut self) -> bool {
        self.next.is_some() || self.inner.has_next()
    }
}

impl<'a, G, I, F> GraphSplitter<'a, G> for CondensingSplitterWrapper<'a, G, I, F>
where
    G: ComponentGraph + 'a,
    I: GraphSplitter<'a, G>,
    F: GraphComponentFilter<G>,
{
    fn graph(&self) -> &'a G {
        self.inner.graph()
    }
}

pub struct NeighbourhoodFindingSplitter<I, N> {
    inner: I,
    finder: N,
}

impl<I, N> NeighbourhoodFindingSplitter<I, N> {
    pub fn new(inner: I, finder: N) -> Self {
        Self { inner, finder }
    }
}

impl<'a, G, I, N> JsIterator<GraphComponent<'a, G>> for NeighbourhoodFindingSplitter<I, N>
where
    G: ComponentGraph + 'a,
    I: RelaxingIterator<VertexId>,
    N: AbstractNeighbourhoodFinder<'a, G>,
{
    fn next(&mut self) -> GraphComponent<'a, G> {
        let vertex = self.inner.next();
        let result = self.finder.find(vertex);
        let mut to_relax = self.finder.inner_vertices(&result);
        to_relax.push(vertex);
        self.inner.relax_all(to_relax);
        result
    }

    fn has_next(&mut self) -> bool {
        self.inner.has_next()
    }
}

impl<'a, G, I, N> GraphSplitter<'a, G> for NeighbourhoodFindingSplitter<I, N>
where
    G: ComponentGraph + 'a,
    I: RelaxingIterator<VertexId>,
    N: AbstractNeighbourhoodFinder<'a, G>,
{
    fn graph(&self) -> &'a G {
        self.finder.graph()
    }
}

pub fn reliable_splitter<G: ComponentGraph + GraphStatistics>(
    graph: &G,
    edge_length_bound: usize,
    max_size: usize,
) -> impl GraphSplitter<'_, G> {
    NeighbourhoodFindingSplitter::new(
        RangeIterator::new(graph.vertices()),
        ReliableNeighbourhoodFinder::new(graph, edge_length_bound, max_size),
    )
}

pub fn connected_splitter<G: ComponentGraph + GraphStatistics>(
    graph: &G,
    edge_length_bound: usize,
    max_size: usize,
) -> impl GraphSplitter<'_, G> {
    reliable_splitter(graph, edge_length_bound, max_size)
}

pub fn reliable_splitter_along_path<'a, G: ComponentGraph + GraphStatistics>(
    graph: &'a G,
    path: &[EdgeId],
    edge_length_bound: usize,
    max_size: usize,
    max_depth: usize,
) -> impl GraphSplitter<'a, G> + use<'a, G> {
    NeighbourhoodFindingSplitter::new(
        PathIterator::new(graph, path),
        PathNeighbourhoodFinder::new(graph, path, edge_length_bound, max_size, max_depth),
    )
}

pub fn standard_splitter<'a, G, C>(
    graph: &'a G,
    collection: C,
    max_size: usize,
    edge_length_bound: usize,
) -> impl GraphSplitter<'a, G>
where
    G: ComponentGraph + GraphStatistics,
    C: IntoIterator<Item = VertexId>,
{
    NeighbourhoodFindingSplitter::new(
        CollectionIterator::new(collection.into_iter()),
        ReliableNeighbourhoodFinder::new(graph, edge_length_bound, max_size),
    )
}

pub fn whole_graph_splitter<G: ComponentGraph + GraphStatistics>(
    graph: &G,
    max_size: usize,
    edge_length_bound: usize,
) -> impl GraphSplitter<'_, G> {
    standard_splitter(graph, graph.vertices(), max_size, edge_length_bound)
}

pub fn vertex_neighborhood<G: ComponentGraph + GraphStatistics>(
    graph: &G,
    vertex: VertexId,
    max_size: usize,
    edge_length_bound: usize,
) -> GraphComponent<'_, G> {
    standard_splitter(graph, [vertex], max_size, edge_length_bound).next()
}

pub fn edge_neighborhood<G: ComponentGraph + GraphStatistics>(
    graph: &G,
    edge: EdgeId,
    max_size: usize,
    edge_length_bound: usize,
) -> GraphComponent<'_, G> {
    vertex_neighborhood(graph, graph.edge_start(edge), max_size, edge_length_bound)
}
