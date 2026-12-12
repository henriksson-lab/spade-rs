// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, Weak};

use super::compressor::Compressor;
use super::dominated_set_finder::DominatedSetFinder;
use crate::common::adt::concurrent_dsu::ConcurrentDsu;
use crate::common::assembly_graph::components::graph_component::GraphComponent;
use crate::common::assembly_graph::core::action_handlers::{ActionHandler, GraphActionHandler};
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::core::graph_iterators::{SmartEdgeSet, SmartSetIterator};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::VertexCondition;
use crate::common::assembly_graph::graph_support::parallel_processing::{
    ParallelChunks, ParallelInterestingElementFinder, PersistentAlgorithmBase,
    PersistentProcessingAlgorithm, ProcessingHooks,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::sequence::range::Range;

#[derive(Clone)]
pub struct LocalizedComponent {
    start_vertex: VertexId,
    end_vertices: BTreeSet<VertexId>,
    vertex_depth: BTreeMap<VertexId, Range>,
    height_to_vertices: BTreeMap<usize, Vec<VertexId>>,
}

impl LocalizedComponent {
    pub fn new(start_vertex: VertexId) -> Self {
        Self {
            start_vertex,
            end_vertices: BTreeSet::from([start_vertex]),
            vertex_depth: BTreeMap::from([(start_vertex, Range::new(0, 0))]),
            height_to_vertices: BTreeMap::from([(0, vec![start_vertex])]),
        }
    }

    fn all_edges_out(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph
            .outgoing_edges(vertex)
            .all(|edge| !self.contains_vertex(graph.edge_end(edge)))
    }

    fn all_edges_in(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph
            .outgoing_edges(vertex)
            .all(|edge| self.contains_vertex(graph.edge_end(edge)))
    }

    fn average(range: Range) -> usize {
        range.start_pos
    }

    pub fn is_end_vertex(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        self.all_edges_out(graph, vertex)
    }

    pub fn add_vertex(&mut self, graph: &PositionGraph, vertex: VertexId, distance: Range) {
        self.vertex_depth.entry(vertex).or_insert(distance);
        self.height_to_vertices
            .entry(Self::average(distance))
            .or_default()
            .push(vertex);
        for edge in graph.incoming_edges(vertex) {
            self.end_vertices.remove(&graph.edge_start(edge));
        }
        if self.is_end_vertex(graph, vertex) {
            self.end_vertices.insert(vertex);
        }
    }

    pub fn check_completeness(&self, graph: &PositionGraph) -> bool {
        self.vertex_depth.keys().all(|&vertex| {
            vertex == self.start_vertex
                || self.all_edges_in(graph, vertex)
                || self.all_edges_out(graph, vertex)
        })
    }

    pub fn needs_projection(&self, graph: &PositionGraph) -> bool {
        for &vertex in self.vertex_depth.keys() {
            if vertex == self.start_vertex {
                continue;
            }
            assert!(self.check_close_neighbour(graph, vertex));
            if graph.incoming_edge_count(vertex) > 1 {
                return true;
            }
        }
        false
    }

    pub fn contains_vertex(&self, vertex: VertexId) -> bool {
        self.vertex_depth.contains_key(&vertex)
    }

    pub fn contains_edge(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        self.contains_vertex(graph.edge_start(edge)) && self.contains_vertex(graph.edge_end(edge))
    }

    pub fn distance_range(&self, vertex: VertexId) -> Range {
        self.vertex_depth[&vertex]
    }

    pub fn avg_distance(&self, vertex: VertexId) -> usize {
        Self::average(self.distance_range(vertex))
    }

    pub fn avg_distances(&self) -> BTreeSet<usize> {
        self.vertex_depth
            .values()
            .copied()
            .map(Self::average)
            .collect()
    }

    pub fn v_size(&self) -> usize {
        self.vertex_depth.len()
    }

    pub fn start_vertex(&self) -> VertexId {
        self.start_vertex
    }

    pub fn end_vertices(&self) -> &BTreeSet<VertexId> {
        &self.end_vertices
    }

    pub fn check_close_neighbour(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph
            .incoming_edges(vertex)
            .all(|edge| self.contains_vertex(graph.edge_start(edge)))
    }

    pub fn as_graph_component<'g>(
        &self,
        graph: &'g PositionGraph,
    ) -> GraphComponent<'g, PositionGraph> {
        GraphComponent::from_vertices(graph, self.vertex_depth.keys(), false, "")
    }

    pub fn contains_conjugate_vertices(&self, graph: &PositionGraph) -> bool {
        let mut conjugates = BTreeSet::new();
        for &vertex in self.vertex_depth.keys() {
            if conjugates.contains(&vertex) {
                return true;
            }
            conjugates.insert(graph.conjugate_vertex(vertex));
        }
        false
    }

    fn handle_delete_vertex(&mut self, vertex: VertexId) {
        assert!(!self.end_vertices.contains(&vertex));
        if let Some(distance) = self.vertex_depth.remove(&vertex) {
            let height = Self::average(distance);
            let vertices = self
                .height_to_vertices
                .get_mut(&height)
                .expect("vertex height exists");
            let index = vertices
                .iter()
                .position(|&id| id == vertex)
                .expect("height lists vertex");
            vertices.remove(index);
            if vertices.is_empty() {
                self.height_to_vertices.remove(&height);
            }
        }
    }

    fn handle_split(&mut self, graph: &PositionGraph, old: EdgeId, first: EdgeId) {
        assert_ne!(old, graph.conjugate_edge(old));
        let start = graph.edge_start(old);
        let end = graph.edge_end(old);
        if self.contains_vertex(start) {
            assert!(self.contains_vertex(end));
            assert!(self.avg_distance(end) > self.avg_distance(start));
            let vertex = graph.edge_end(first);
            let mut distance = self.distance_range(start);
            distance.shift(graph.edge_length(first) as i32);
            self.vertex_depth.entry(vertex).or_insert(distance);
            self.height_to_vertices
                .entry(Self::average(distance))
                .or_default()
                .push(vertex);
        }
    }

    pub fn height_to_vertices(&self) -> &BTreeMap<usize, Vec<VertexId>> {
        &self.height_to_vertices
    }

    pub fn vertices_on_height(&self, height: usize) -> BTreeSet<VertexId> {
        self.height_to_vertices
            .get(&height)
            .into_iter()
            .flatten()
            .copied()
            .collect()
    }
}

pub struct SkeletonTree {
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
}

impl SkeletonTree {
    pub fn new(graph: &PositionGraph, edges: BTreeSet<EdgeId>) -> Self {
        let vertices = edges
            .iter()
            .flat_map(|&edge| [graph.edge_start(edge), graph.edge_end(edge)])
            .collect();
        Self { edges, vertices }
    }

    pub fn edges(&self) -> &BTreeSet<EdgeId> {
        &self.edges
    }

    pub fn vertices(&self) -> &BTreeSet<VertexId> {
        &self.vertices
    }

    pub fn contains_edge(&self, edge: EdgeId) -> bool {
        self.edges.contains(&edge)
    }

    pub fn contains_vertex(&self, vertex: VertexId) -> bool {
        self.vertices.contains(&vertex)
    }

    fn handle_delete_vertex(&self, vertex: VertexId) {
        assert!(!self.contains_vertex(vertex));
    }

    fn handle_delete_edge(&self, edge: EdgeId) {
        assert!(!self.contains_edge(edge));
    }

    fn handle_glue(&mut self, edge: EdgeId, second: EdgeId) {
        if self.edges.remove(&second) {
            self.edges.insert(edge);
        }
    }

    fn handle_split(&mut self, graph: &PositionGraph, old: EdgeId, first: EdgeId, second: EdgeId) {
        assert_ne!(old, graph.conjugate_edge(old));
        if self.edges.remove(&old) {
            self.vertices.insert(graph.edge_end(first));
            self.edges.extend([first, second]);
        }
    }
}

pub type MixedColor = usize;
pub type PrimitiveColor = usize;

pub struct ComponentColoring {
    color_count: usize,
    vertex_colors: BTreeMap<VertexId, MixedColor>,
}

impl ComponentColoring {
    pub fn new(graph: &PositionGraph, component: &LocalizedComponent) -> Self {
        let color_count = component.end_vertices().len();
        assert!(color_count <= usize::BITS as usize);
        let mut coloring = Self {
            color_count,
            vertex_colors: BTreeMap::new(),
        };
        coloring.color_component(graph, component);
        coloring
    }

    pub fn count_primitive_colors(&self, color: MixedColor) -> usize {
        let count = (0..self.color_count)
            .filter(|&shift| color & (1 << shift) != 0)
            .count();
        assert!(count > 0);
        count
    }

    pub fn get_any_primitive_color(&self, color: MixedColor) -> PrimitiveColor {
        (0..self.color_count)
            .find(|&shift| color & (1 << shift) != 0)
            .expect("component color has a primitive color")
    }

    pub fn is_subset(&self, superset: MixedColor, subset: MixedColor) -> bool {
        superset | subset == superset
    }

    fn count_vertex_color(&self, graph: &PositionGraph, vertex: VertexId) -> MixedColor {
        graph
            .outgoing_edges(vertex)
            .fold(0, |color, edge| color | self.edge_color(graph, edge))
    }

    fn count_and_set_vertex_color(&mut self, graph: &PositionGraph, vertex: VertexId) {
        let color = self.count_vertex_color(graph, vertex);
        self.vertex_colors.entry(vertex).or_insert(color);
    }

    fn color_component(&mut self, graph: &PositionGraph, component: &LocalizedComponent) {
        for (index, &vertex) in component.end_vertices().iter().enumerate() {
            self.vertex_colors.entry(vertex).or_insert(1 << index);
        }
        for vertices in component.height_to_vertices().values().rev() {
            for &vertex in vertices.iter().rev() {
                if !self.vertex_colors.contains_key(&vertex) {
                    self.count_and_set_vertex_color(graph, vertex);
                }
            }
        }
    }

    pub fn vertex_color(&self, vertex: VertexId) -> MixedColor {
        self.vertex_colors[&vertex]
    }

    pub fn edge_color(&self, graph: &PositionGraph, edge: EdgeId) -> MixedColor {
        self.vertex_color(graph.edge_end(edge))
    }

    fn handle_delete_vertex(&mut self, vertex: VertexId) {
        self.vertex_colors.remove(&vertex);
    }

    fn handle_glue(
        &self,
        graph: &PositionGraph,
        component: &LocalizedComponent,
        first: EdgeId,
        second: EdgeId,
    ) {
        if component.contains_edge(graph, first) {
            assert!(component.contains_edge(graph, second));
            assert!(self.is_subset(
                self.edge_color(graph, second),
                self.edge_color(graph, first)
            ));
        }
    }

    fn handle_split(
        &mut self,
        graph: &PositionGraph,
        component: &LocalizedComponent,
        old: EdgeId,
        first: EdgeId,
    ) {
        assert_ne!(old, graph.conjugate_edge(old));
        if component.contains_edge(graph, old) {
            self.count_and_set_vertex_color(graph, graph.edge_end(first));
        }
    }
}

pub struct SkeletonTreeFinder<'a> {
    graph: &'a PositionGraph,
    component: &'a LocalizedComponent,
    coloring: &'a ComponentColoring,
    level_heights: Vec<usize>,
    current_level: usize,
    current_color_partition: ConcurrentDsu,
    good_vertices: BTreeSet<VertexId>,
    good_edges: BTreeSet<EdgeId>,
    next_edges: BTreeMap<VertexId, Vec<EdgeId>>,
    subtree_coverage: BTreeMap<VertexId, usize>,
}

impl<'a> SkeletonTreeFinder<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        component: &'a LocalizedComponent,
        coloring: &'a ComponentColoring,
    ) -> Self {
        let level_heights: Vec<_> = component.avg_distances().into_iter().collect();
        let mut finder = Self {
            graph,
            component,
            coloring,
            current_level: level_heights.len(),
            level_heights,
            current_color_partition: ConcurrentDsu::new(component.end_vertices().len()),
            good_vertices: BTreeSet::new(),
            good_edges: BTreeSet::new(),
            next_edges: BTreeMap::new(),
            subtree_coverage: BTreeMap::new(),
        };
        finder.init();
        finder
    }

    fn consistent_with_partition(&self, color: MixedColor) -> bool {
        self.current_color_partition
            .set_size(self.get_corresponding_disjoint_set(color))
            == self.coloring.count_primitive_colors(color)
    }

    fn is_good_edge(&self, edge: EdgeId) -> bool {
        let end = self.graph.edge_end(edge);
        self.good_vertices.contains(&end)
            && self.consistent_with_partition(self.coloring.vertex_color(end))
    }

    fn good_outgoing_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.graph
            .outgoing_edges(vertex)
            .filter(|&edge| self.is_good_edge(edge))
    }

    fn good_outgoing_edges_from_vertices(&self, vertices: &BTreeSet<VertexId>) -> Vec<EdgeId> {
        vertices
            .iter()
            .filter(|vertex| !self.component.end_vertices().contains(vertex))
            .flat_map(|&vertex| self.good_outgoing_edges(vertex))
            .collect()
    }

    fn get_corresponding_disjoint_set(&self, color: MixedColor) -> PrimitiveColor {
        self.current_color_partition
            .find_set(self.coloring.get_any_primitive_color(color))
    }

    fn update_color_partition_with_vertex(&self, vertex: VertexId) {
        let first = self
            .graph
            .outgoing_edges(vertex)
            .next()
            .expect("inner vertex has outgoing edges");
        let disjoint_set =
            self.get_corresponding_disjoint_set(self.coloring.edge_color(self.graph, first));
        for edge in self.graph.outgoing_edges(vertex) {
            self.current_color_partition.unite(
                disjoint_set,
                self.get_corresponding_disjoint_set(self.coloring.edge_color(self.graph, edge)),
            );
        }
    }

    fn is_good_vertex(&self, vertex: VertexId) -> bool {
        let color = self.coloring.vertex_color(vertex);
        if !self.consistent_with_partition(color) {
            return false;
        }
        let union_color = self
            .graph
            .outgoing_edges(vertex)
            .filter(|edge| self.good_edges.contains(edge))
            .fold(0, |acc, edge| {
                acc | self.coloring.edge_color(self.graph, edge)
            });
        color == union_color
    }

    fn init(&mut self) {
        self.current_level = self.level_heights.len();
        for &vertex in self.component.end_vertices() {
            self.good_vertices.insert(vertex);
            self.subtree_coverage.insert(vertex, 0);
        }
    }

    fn absolute_coverage(&self, edge: EdgeId) -> usize {
        (CoverageIndex.coverage(self.graph, edge) * self.graph.edge_length(edge) as f64) as usize
    }

    fn update_next_edges_and_coverage(&mut self, vertex: VertexId) {
        let mut best_subtree_coverage = BTreeMap::new();
        let mut best_alternatives = BTreeMap::new();
        for edge in self.graph.outgoing_edges(vertex) {
            if self.good_edges.contains(&edge) {
                let end = self.graph.edge_end(edge);
                let color = self.coloring.edge_color(self.graph, edge);
                let coverage =
                    self.subtree_coverage[&end].wrapping_add(self.absolute_coverage(edge));
                let best = best_subtree_coverage.entry(color).or_default();
                if coverage >= *best {
                    *best = coverage;
                    best_alternatives.insert(color, edge);
                }
            }
        }
        // Native value_set removes duplicates for both the coverage sum and edge list.
        let coverage = best_subtree_coverage
            .into_values()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .fold(0_usize, usize::wrapping_add);
        let edges = best_alternatives
            .into_values()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        self.next_edges.insert(vertex, edges);
        self.subtree_coverage.insert(vertex, coverage);
    }

    pub fn get_tree_edges(&self) -> BTreeSet<EdgeId> {
        let mut edges = BTreeSet::new();
        let mut queue = VecDeque::from([self.component.start_vertex()]);
        while let Some(vertex) = queue.pop_front() {
            if let Some(next) = self.next_edges.get(&vertex) {
                for &edge in next {
                    edges.insert(edge);
                    queue.push_back(self.graph.edge_end(edge));
                }
            }
        }
        edges
    }

    pub fn get_tree(&self) -> &BTreeMap<VertexId, Vec<EdgeId>> {
        &self.next_edges
    }

    pub fn find_tree(&mut self) -> bool {
        while self.current_level > 0 {
            self.current_level -= 1;
            let height = self.level_heights[self.current_level];
            let level_vertices = self.component.vertices_on_height(height);
            assert!(!level_vertices.is_empty());
            let outgoing = self.good_outgoing_edges_from_vertices(&level_vertices);
            self.good_edges.extend(outgoing);
            for vertex in level_vertices {
                if !self.component.end_vertices().contains(&vertex) {
                    self.update_color_partition_with_vertex(vertex);
                    if self.is_good_vertex(vertex) {
                        self.good_vertices.insert(vertex);
                        self.update_next_edges_and_coverage(vertex);
                    }
                }
            }
        }
        self.good_vertices.contains(&self.component.start_vertex())
    }
}

pub struct LocalizedComponentFinder {
    length_diff_threshold: usize,
    component: LocalizedComponent,
    dominated: BTreeMap<VertexId, Range>,
    interfering: BTreeSet<VertexId>,
}

impl LocalizedComponentFinder {
    const EXIT_BOUND: usize = 32;

    pub fn new(
        graph: &PositionGraph,
        max_length: usize,
        length_diff_threshold: usize,
        start: VertexId,
    ) -> Self {
        let mut dominated = DominatedSetFinder::new(graph, start, max_length, usize::MAX);
        dominated.fill_dominated();
        Self {
            length_diff_threshold,
            component: LocalizedComponent::new(start),
            dominated: dominated.dominated().clone(),
            interfering: BTreeSet::new(),
        }
    }

    fn check_completeness(&self, graph: &PositionGraph) -> bool {
        if self.interfering.is_empty() {
            assert!(self.component.check_completeness(graph));
            return true;
        }
        false
    }

    fn process_locality(&mut self, graph: &PositionGraph, processing_vertex: VertexId) -> bool {
        let mut processed = false;
        let mut unprocessed = Vec::new();
        for edge in graph.outgoing_edges(processing_vertex) {
            let neighbor = graph.edge_end(edge);
            if self.component.contains_vertex(neighbor) {
                processed = true;
            } else {
                unprocessed.push(neighbor);
            }
        }
        if processed {
            for vertex in unprocessed {
                if !self.dominated.contains_key(&vertex) {
                    return false;
                }
                self.interfering.insert(vertex);
            }
        }
        true
    }

    fn add_vertex_with_backward_paths(&mut self, graph: &PositionGraph, vertex: VertexId) -> bool {
        let mut queue = VecDeque::from([vertex]);
        while let Some(next) = queue.pop_front() {
            if !self.process_locality(graph, next) {
                return false;
            }
            if !self.component.contains_vertex(next) {
                self.component
                    .add_vertex(graph, next, self.dominated[&next]);
                queue.extend(
                    graph
                        .incoming_edges(next)
                        .map(|edge| graph.edge_start(edge)),
                );
            }
        }
        true
    }

    fn closest_neighbour(&self) -> Option<VertexId> {
        self.dominated
            .iter()
            .filter(|&(&vertex, range)| {
                !self.component.contains_vertex(vertex) && range.start_pos < usize::MAX
            })
            .min_by_key(|&(_, range)| range.start_pos)
            .map(|(&vertex, _)| vertex)
    }

    fn process_interfering_vertex(&mut self, graph: &PositionGraph, vertex: VertexId) -> bool {
        self.interfering.remove(&vertex);
        self.add_vertex_with_backward_paths(graph, vertex)
    }

    fn check_path_lengths(&self, graph: &PositionGraph) -> bool {
        assert!(self.check_completeness(graph));
        self.component.end_vertices().iter().all(|&vertex| {
            self.component.distance_range(vertex).size() <= self.length_diff_threshold
        })
    }

    fn check_positive_height_diff(&self, graph: &PositionGraph) -> bool {
        self.component
            .as_graph_component(graph)
            .edge_iter()
            .all(|edge| {
                self.component.avg_distance(graph.edge_end(edge))
                    > self.component.avg_distance(graph.edge_start(edge))
            })
    }

    fn close_component(&mut self, graph: &PositionGraph) -> bool {
        while let Some(&vertex) = self.interfering.first() {
            if !self.process_interfering_vertex(graph, vertex) {
                return false;
            }
        }
        true
    }

    pub fn proceed_further(&mut self, graph: &PositionGraph) -> bool {
        loop {
            let Some(vertex) = self.closest_neighbour() else {
                return false;
            };
            self.interfering.insert(vertex);
            if !self.close_component(graph) {
                return false;
            }
            if self.component.needs_projection(graph) {
                break;
            }
        }
        self.check_path_lengths(graph)
            && self.check_positive_height_diff(graph)
            && !self.component.contains_conjugate_vertices(graph)
            && self.component.end_vertices().len() <= Self::EXIT_BOUND
    }

    pub fn component(&self) -> &LocalizedComponent {
        &self.component
    }
}

pub struct CandidateFinder {
    max_length: usize,
    length_diff: usize,
}

impl CandidateFinder {
    pub fn new(max_length: usize, length_diff: usize) -> Self {
        Self {
            max_length,
            length_diff,
        }
    }
}

impl VertexCondition for CandidateFinder {
    fn check(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        let mut finder =
            LocalizedComponentFinder::new(graph, self.max_length, self.length_diff, vertex);
        while finder.proceed_further(graph) {
            let component = finder.component();
            let coloring = ComponentColoring::new(graph, component);
            let mut tree_finder = SkeletonTreeFinder::new(graph, component, &coloring);
            if tree_finder.find_tree() {
                return true;
            }
        }
        false
    }
}

struct ProjectionState {
    component: LocalizedComponent,
    coloring: ComponentColoring,
    tree: SkeletonTree,
}

struct ProjectionHandler {
    state: Weak<Mutex<ProjectionState>>,
}

impl ActionHandler<DeBruijnDataMaster> for ProjectionHandler {
    fn is_alive(&self) -> bool {
        self.state.strong_count() > 0
    }

    fn handle_delete_vertex(&mut self, _graph: &mut PositionGraph, vertex: VertexId) {
        if let Some(state) = self.state.upgrade() {
            let mut state = state.lock().expect("projection state is available");
            state.component.handle_delete_vertex(vertex);
            state.coloring.handle_delete_vertex(vertex);
            state.tree.handle_delete_vertex(vertex);
        }
    }

    fn handle_delete_edge(&mut self, _graph: &mut PositionGraph, edge: EdgeId) {
        if let Some(state) = self.state.upgrade() {
            state
                .lock()
                .expect("projection state is available")
                .tree
                .handle_delete_edge(edge);
        }
    }

    fn handle_merge(&mut self, _graph: &mut PositionGraph, _old: &[EdgeId], _new: EdgeId) {
        assert!(!self.is_alive(), "component projection cannot merge edges");
    }

    fn handle_glue(
        &mut self,
        graph: &mut PositionGraph,
        edge: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        if let Some(state) = self.state.upgrade() {
            let mut state = state.lock().expect("projection state is available");
            state
                .coloring
                .handle_glue(graph, &state.component, first, second);
            state.tree.handle_glue(edge, second);
        }
    }

    fn handle_split(
        &mut self,
        graph: &mut PositionGraph,
        old: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        if let Some(state) = self.state.upgrade() {
            let mut state = state.lock().expect("projection state is available");
            let ProjectionState {
                component,
                coloring,
                tree,
            } = &mut *state;
            component.handle_split(graph, old, first);
            coloring.handle_split(graph, component, old, first);
            tree.handle_split(graph, old, first, second);
        }
    }
}

pub struct ComponentProjector {
    state: Arc<Mutex<ProjectionState>>,
}

impl ComponentProjector {
    pub fn new(
        component: LocalizedComponent,
        coloring: ComponentColoring,
        tree: SkeletonTree,
    ) -> Self {
        Self {
            state: Arc::new(Mutex::new(ProjectionState {
                component,
                coloring,
                tree,
            })),
        }
    }

    fn split_component(&self, graph: &mut Graph) -> bool {
        let (heights, edges) = {
            let state = self.state.lock().expect("projection state is available");
            let component = &state.component;
            (
                component.avg_distances(),
                component.as_graph_component(graph).edges().clone(),
            )
        };

        for mut edge in edges {
            let (start, end) = {
                let state = self.state.lock().expect("projection state is available");
                (
                    state.component.avg_distance(graph.edge_start(edge)),
                    state.component.avg_distance(graph.edge_end(edge)),
                )
            };
            let mut offset = start;
            for &height in heights.range(start..=end) {
                if height == start || height == end {
                    continue;
                }
                let position = height - offset;
                if position >= graph.edge_length(edge) {
                    return false;
                }
                let (first, second) = graph.split_edge(edge, position);
                let state = self.state.lock().expect("projection state is available");
                assert_eq!(state.component.avg_distance(graph.edge_end(first)), height);
                edge = second;
                offset = height;
            }
        }
        true
    }

    fn corresponding_tree_edge(&self, graph: &PositionGraph, edge: EdgeId) -> EdgeId {
        let state = self.state.lock().expect("projection state is available");
        let component = &state.component;
        let start = component.avg_distance(graph.edge_start(edge));
        let end = component.avg_distance(graph.edge_end(edge));
        let color = state.coloring.edge_color(graph, edge);
        for vertex in component.vertices_on_height(start) {
            if !component.end_vertices().contains(&vertex) {
                for candidate in graph.outgoing_edges(vertex) {
                    assert_eq!(component.avg_distance(graph.edge_end(candidate)), end);
                    if state.tree.contains_edge(candidate)
                        && state
                            .coloring
                            .is_subset(state.coloring.edge_color(graph, candidate), color)
                    {
                        return candidate;
                    }
                }
            }
        }
        panic!("no corresponding skeleton-tree edge");
    }

    pub fn project_component(self, graph: &mut Graph) -> (bool, LocalizedComponent) {
        let handler = graph.add_action_handler(GraphActionHandler::new(
            "complex bulge projection",
            ProjectionHandler {
                state: Arc::downgrade(&self.state),
            },
        ));
        let split = self.split_component(graph);
        if split {
            let edges = {
                let state = self.state.lock().expect("projection state is available");
                state.component.as_graph_component(graph).edges().clone()
            };
            let iterator =
                SmartSetIterator::from_elements(graph, edges, false, false, |_, _| (), |_, _| true);
            while let Some(edge) = iterator.current() {
                let target = self.corresponding_tree_edge(graph, edge);
                if target != edge {
                    graph.glue_edges(edge, target);
                }
                iterator.advance();
            }
            graph.remove_action_handler(iterator.handler_id());
        }

        graph.remove_action_handler(handler);
        let state = Arc::into_inner(self.state)
            .expect("projection state has one owner")
            .into_inner()
            .expect("projection state is available");
        (split, state.component)
    }
}

pub type ComplexBulgePictureWriter<'a> =
    dyn FnMut(&GraphComponent<'_, PositionGraph>, Option<&BTreeSet<EdgeId>>, &Path) + 'a;

pub fn print_component(
    graph: &PositionGraph,
    component: &LocalizedComponent,
    tree: Option<&SkeletonTree>,
    file_name: &Path,
    writer: &mut ComplexBulgePictureWriter<'_>,
) {
    writer(
        &component.as_graph_component(graph),
        tree.map(SkeletonTree::edges),
        file_name,
    );
}

struct ComplexBulgeProcessor<'a> {
    candidate_finder: CandidateFinder,
    protected_edges: Option<&'a SmartEdgeSet>,
    pictures: Option<(PathBuf, Box<ComplexBulgePictureWriter<'a>>)>,
}

impl ComplexBulgeProcessor<'_> {
    fn process_component(
        &mut self,
        graph: &mut Graph,
        component: LocalizedComponent,
        candidate_count: usize,
    ) -> (bool, LocalizedComponent) {
        let coloring = ComponentColoring::new(graph, &component);
        let mut tree_finder = SkeletonTreeFinder::new(graph, &component, &coloring);
        if !tree_finder.find_tree() {
            if let Some((directory, writer)) = &mut self.pictures {
                let name = format!("{}.dot", component.start_vertex().int_id());
                print_component(
                    graph,
                    &component,
                    None,
                    &directory.join("fail").join(name),
                    writer.as_mut(),
                );
            }
            return (false, component);
        }

        let tree = SkeletonTree::new(graph, tree_finder.get_tree_edges());
        if let Some(protected) = self.protected_edges {
            let protected = protected.lock();
            if tree.edges().iter().any(|edge| protected.contains(edge)) {
                return (false, component);
            }
        }

        if let Some((directory, writer)) = &mut self.pictures {
            let name = format!(
                "{}_{candidate_count}.dot",
                component.start_vertex().int_id()
            );
            print_component(
                graph,
                &component,
                Some(&tree),
                &directory.join("success").join(name),
                writer.as_mut(),
            );
        }

        ComponentProjector::new(component, coloring, tree).project_component(graph)
    }

    fn inner_process(
        &mut self,
        graph: &mut Graph,
        vertex: VertexId,
        vertices_to_post_process: &mut Vec<VertexId>,
    ) -> bool {
        let mut candidate_count = 0;
        let mut finder = LocalizedComponentFinder::new(
            graph,
            self.candidate_finder.max_length,
            self.candidate_finder.length_diff,
            vertex,
        );
        while finder.proceed_further(graph) {
            candidate_count += 1;
            let (projected, component) =
                self.process_component(graph, finder.component().clone(), candidate_count);
            if projected {
                vertices_to_post_process.extend(component.as_graph_component(graph).vertex_iter());
                return true;
            }
            // Native graph callbacks also update the finder's active component during a failed split.
            finder.component = component;
        }
        false
    }

    fn neighbours(graph: &PositionGraph, vertex: VertexId) -> BTreeSet<VertexId> {
        graph
            .incident_edges(vertex)
            .into_iter()
            .flat_map(|edge| [graph.edge_start(edge), graph.edge_end(edge)])
            .collect()
    }
}

impl ProcessingHooks<VertexId> for ComplexBulgeProcessor<'_> {
    fn process(
        &mut self,
        graph: &mut Graph,
        vertex: VertexId,
        return_for_consideration: &mut dyn FnMut(&PositionGraph, VertexId),
    ) -> bool {
        let added_vertices = SmartSetIterator::new(graph, true, false);
        let mut vertices_to_post_process = Vec::new();
        let projected = self.inner_process(graph, vertex, &mut vertices_to_post_process);
        if projected {
            for vertex in vertices_to_post_process {
                for neighbour in Self::neighbours(graph, vertex) {
                    return_for_consideration(graph, neighbour);
                }
                graph.compress_vertex(vertex);
            }
        } else {
            // Compress any vertices introduced by a failed projection split.
            let compressor = Compressor::new(true);
            while let Some(vertex) = added_vertices.current() {
                compressor.compress_vertex(graph, vertex);
                added_vertices.advance();
            }
        }
        graph.remove_action_handler(added_vertices.handler_id());
        projected
    }
}

pub struct ComplexBulgeRemover<'a> {
    base: PersistentProcessingAlgorithm<VertexId>,
    processor: ComplexBulgeProcessor<'a>,
    chunks: ParallelChunks,
}

impl<'a> ComplexBulgeRemover<'a> {
    pub fn new(
        graph: &mut Graph,
        max_length: usize,
        length_diff: usize,
        protected_edges: Option<&'a SmartEdgeSet>,
        chunks: impl Into<ParallelChunks>,
    ) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(graph, false, |_, _| (), false),
            processor: ComplexBulgeProcessor {
                candidate_finder: CandidateFinder::new(max_length, length_diff),
                protected_edges,
                pictures: None,
            },
            chunks,
        }
    }

    pub fn with_picture_writer(
        mut self,
        directory: PathBuf,
        writer: Box<ComplexBulgePictureWriter<'a>>,
    ) -> io::Result<Self> {
        fs::create_dir_all(directory.join("success"))?;
        fs::create_dir_all(directory.join("fail"))?;
        self.processor.pictures = Some((directory, writer));
        Ok(self)
    }
}

impl PersistentAlgorithmBase for ComplexBulgeRemover<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let candidate_finder = CandidateFinder::new(
            self.processor.candidate_finder.max_length,
            self.processor.candidate_finder.length_diff,
        );
        let finder = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, vertex| candidate_finder.check(graph, vertex),
            self.chunks,
        );
        self.base.run(
            graph,
            &finder,
            &mut self.processor,
            force_primary_launch,
            iter_run_progress,
        )
    }
}
