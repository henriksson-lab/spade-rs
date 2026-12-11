// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet, VecDeque, btree_map::Entry};

use super::cleaner::clean_isolated_vertices;
use super::compressor::compress_all_vertices;
use crate::common::assembly_graph::components::splitters::long_edges_exclusive_splitter;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    TerminalVertexCondition, VertexCondition,
};
use crate::common::assembly_graph::graph_support::edge_removal::{
    ComponentRemover, EdgeRemovalHandler,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

pub type FlowVertexId = usize;
pub type FlowEdgeId = (FlowVertexId, FlowVertexId);

pub struct FlowGraph {
    vertex_mapping: BTreeMap<VertexId, FlowVertexId>,
    capacities: Vec<BTreeMap<FlowVertexId, i32>>,
    source: FlowVertexId,
    sink: FlowVertexId,
}

impl FlowGraph {
    pub fn new() -> Self {
        let mut graph = Self {
            vertex_mapping: BTreeMap::new(),
            capacities: Vec::new(),
            source: 0,
            sink: 0,
        };
        graph.source = graph.add_flow_vertex();
        graph.sink = graph.add_flow_vertex();
        graph
    }

    fn add_flow_vertex(&mut self) -> FlowVertexId {
        let vertex = self.capacities.len();
        self.capacities.push(BTreeMap::new());
        vertex
    }

    fn push_edge_flow(&mut self, edge: FlowEdgeId, capacity: i32) {
        let (start, end) = edge;
        let forward = self.capacities[start].entry(end).or_default();
        assert!(*forward >= capacity);
        *forward -= capacity;
        *self.capacities[end].entry(start).or_default() += capacity;
    }

    fn add_flow_edge(&mut self, start: FlowVertexId, end: FlowVertexId, capacity: i32) {
        *self.capacities[start].entry(end).or_default() += capacity;
        self.capacities[end].entry(start).or_default();
    }

    pub fn get_corresponding_vertex(&self, vertex: VertexId) -> FlowVertexId {
        self.vertex_mapping[&vertex]
    }

    pub fn has_corresponding_vertex(&self, vertex: VertexId) -> bool {
        // Preserves the original predicate, which returns true for an absent mapping.
        !self.vertex_mapping.contains_key(&vertex)
    }

    pub fn add_vertex(&mut self, vertex: VertexId) -> FlowVertexId {
        let new_vertex = self.add_flow_vertex();
        self.vertex_mapping.insert(vertex, new_vertex);
        new_vertex
    }

    pub fn add_edge(&mut self, start: VertexId, end: VertexId, capacity: i32) {
        self.add_flow_edge(
            self.get_corresponding_vertex(start),
            self.get_corresponding_vertex(end),
            capacity,
        );
    }

    pub fn add_source(&mut self, vertex: VertexId, capacity: i32) {
        self.add_flow_edge(self.source, self.get_corresponding_vertex(vertex), capacity);
    }

    pub fn add_sink(&mut self, vertex: VertexId, capacity: i32) {
        self.add_flow_edge(self.get_corresponding_vertex(vertex), self.sink, capacity);
    }

    pub fn source(&self) -> FlowVertexId {
        self.source
    }

    pub fn sink(&self) -> FlowVertexId {
        self.sink
    }

    pub fn connected(&self, start: FlowVertexId, end: FlowVertexId) -> bool {
        self.get_capacity(start, end) > 0
    }

    pub fn outgoing_edges(&self, vertex: FlowVertexId) -> Vec<FlowEdgeId> {
        self.capacities[vertex]
            .iter()
            .filter_map(|(&next, &capacity)| (capacity > 0).then_some((vertex, next)))
            .collect()
    }

    pub fn incoming_edges(&self, vertex: FlowVertexId) -> Vec<FlowEdgeId> {
        self.capacities[vertex]
            .keys()
            .filter_map(|&previous| {
                self.connected(previous, vertex)
                    .then_some((previous, vertex))
            })
            .collect()
    }

    pub fn outgoing_edges_count(&self, vertex: FlowVertexId) -> usize {
        self.outgoing_edges(vertex).len()
    }

    pub fn incoming_edges_count(&self, vertex: FlowVertexId) -> usize {
        self.incoming_edges(vertex).len()
    }

    pub fn edge_start(&self, edge: FlowEdgeId) -> FlowVertexId {
        edge.0
    }

    pub fn edge_end(&self, edge: FlowEdgeId) -> FlowVertexId {
        edge.1
    }

    pub fn vertices(&self) -> impl Iterator<Item = FlowVertexId> {
        0..self.capacities.len()
    }

    pub fn get_capacity(&self, start: FlowVertexId, end: FlowVertexId) -> i32 {
        self.capacities
            .get(start)
            .and_then(|row| row.get(&end))
            .copied()
            .unwrap_or(0)
    }

    pub fn push_flow(&mut self, path: &[FlowVertexId], capacity: i32) {
        assert_eq!(path.first(), Some(&self.source));
        assert_eq!(path.last(), Some(&self.sink));
        for edge in path.windows(2) {
            self.push_edge_flow((edge[0], edge[1]), capacity);
        }
    }
}

impl Default for FlowGraph {
    fn default() -> Self {
        Self::new()
    }
}

pub struct Bfs<'a> {
    graph: &'a FlowGraph,
}

impl<'a> Bfs<'a> {
    pub fn new(graph: &'a FlowGraph) -> Self {
        Self { graph }
    }

    fn restore_answer(
        start: FlowVertexId,
        end: FlowVertexId,
        previous: &BTreeMap<FlowVertexId, FlowVertexId>,
    ) -> Vec<FlowVertexId> {
        let mut path = vec![end];
        let mut current = end;
        while current != start {
            current = previous[&current];
            path.push(current);
        }
        path.reverse();
        path
    }

    pub fn go(&self, start: FlowVertexId, finish: FlowVertexId) -> Vec<FlowVertexId> {
        let mut queue = VecDeque::from([start]);
        let mut previous = BTreeMap::from([(start, start)]);
        while let Some(current) = queue.pop_front() {
            for (_, next) in self.graph.outgoing_edges(current) {
                if let Entry::Vacant(entry) = previous.entry(next) {
                    entry.insert(current);
                    queue.push_back(next);
                }
                if next == finish {
                    return Self::restore_answer(start, finish, &previous);
                }
            }
        }
        Vec::new()
    }
}

pub struct MaxFlowFinder<'a> {
    graph: &'a mut FlowGraph,
}

impl<'a> MaxFlowFinder<'a> {
    pub fn new(graph: &'a mut FlowGraph) -> Self {
        Self { graph }
    }

    fn min_capacity(&self, path: &[FlowVertexId]) -> i32 {
        path.windows(2)
            .map(|pair| self.graph.get_capacity(pair[0], pair[1]))
            .min()
            .expect("flow path has at least one edge")
    }

    pub fn find(&mut self) {
        loop {
            let path = Bfs::new(self.graph).go(self.graph.source(), self.graph.sink());
            if path.is_empty() {
                break;
            }
            let capacity = self.min_capacity(&path);
            assert!(capacity > 0);
            self.graph.push_flow(&path, capacity);
        }
    }
}

pub struct TopSorter<'a> {
    graph: &'a FlowGraph,
}

impl<'a> TopSorter<'a> {
    pub fn new(graph: &'a FlowGraph) -> Self {
        Self { graph }
    }

    fn find(
        &self,
        vertex: FlowVertexId,
        result: &mut Vec<FlowVertexId>,
        visited: &mut BTreeSet<FlowVertexId>,
    ) {
        visited.insert(vertex);
        for (_, next) in self.graph.outgoing_edges(vertex) {
            if !visited.contains(&next) {
                self.find(next, result, visited);
            }
        }
        result.push(vertex);
    }

    pub fn sort(&self) -> Vec<FlowVertexId> {
        let mut result = Vec::new();
        let mut visited = BTreeSet::new();
        for vertex in self.graph.vertices() {
            if !visited.contains(&vertex) {
                self.find(vertex, &mut result, &mut visited);
            }
        }
        result
    }
}

pub struct ReverseDfsComponentFinder<'a> {
    graph: &'a FlowGraph,
}

impl<'a> ReverseDfsComponentFinder<'a> {
    pub fn new(graph: &'a FlowGraph) -> Self {
        Self { graph }
    }

    fn find_from(
        &self,
        vertex: FlowVertexId,
        result: &mut BTreeMap<FlowVertexId, usize>,
        component: usize,
    ) {
        result.insert(vertex, component);
        for (next, _) in self.graph.incoming_edges(vertex) {
            if !result.contains_key(&next) {
                self.find_from(next, result, component);
            }
        }
    }

    pub fn find(&self, order: &[FlowVertexId]) -> BTreeMap<FlowVertexId, usize> {
        let mut result = BTreeMap::new();
        let mut component = 0;
        for &vertex in order.iter().rev() {
            if !result.contains_key(&vertex) {
                self.find_from(vertex, &mut result, component);
                component += 1;
            }
        }
        result
    }
}

pub struct StronglyConnectedComponentFinder<'a> {
    graph: &'a FlowGraph,
}

impl<'a> StronglyConnectedComponentFinder<'a> {
    pub fn new(graph: &'a FlowGraph) -> Self {
        Self { graph }
    }

    pub fn colour_components(&self) -> BTreeMap<FlowVertexId, usize> {
        let order = TopSorter::new(self.graph).sort();
        ReverseDfsComponentFinder::new(self.graph).find(&order)
    }
}

pub struct MaxFlowEcRemover {
    max_length: usize,
    uniqueness_length: usize,
    plausibility_length: usize,
}

impl MaxFlowEcRemover {
    pub fn new(
        max_length: usize,
        uniqueness_length: usize,
        plausibility_length: usize,
        _removal_handler: Option<Box<EdgeRemovalHandler<'_>>>,
    ) -> Self {
        assert!(uniqueness_length >= plausibility_length);
        assert!(plausibility_length > max_length);
        Self {
            max_length,
            uniqueness_length,
            plausibility_length,
        }
    }

    fn is_terminal(graph: &PositionGraph, vertex: VertexId) -> bool {
        TerminalVertexCondition.check(graph, vertex)
    }

    fn is_tip(graph: &PositionGraph, edge: EdgeId) -> bool {
        Self::is_terminal(graph, graph.edge_start(edge))
            || Self::is_terminal(graph, graph.edge_end(edge))
    }

    fn is_suspicious(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_length(edge) <= self.max_length && !Self::is_tip(graph, edge)
    }

    fn collect_unused_edges(
        &self,
        graph: &PositionGraph,
        component: &BTreeSet<VertexId>,
        flow: &FlowGraph,
        colouring: &BTreeMap<FlowVertexId, usize>,
    ) -> BTreeSet<EdgeId> {
        let mut unused = BTreeSet::new();
        for &start in component {
            for edge in graph.outgoing_edges(start) {
                let end = graph.edge_end(edge);
                if component.contains(&end)
                    && self.is_suspicious(graph, edge)
                    && colouring[&flow.get_corresponding_vertex(start)]
                        != colouring[&flow.get_corresponding_vertex(end)]
                {
                    unused.insert(edge);
                }
            }
        }
        unused
    }

    fn check_complete_flow(flow: &FlowGraph) -> bool {
        flow.outgoing_edges_count(flow.source()) == 0 && flow.incoming_edges_count(flow.sink()) == 0
    }

    fn is_plausible(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_length(edge) >= self.plausibility_length && !Self::is_tip(graph, edge)
    }

    fn is_unique(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        graph.edge_length(edge) >= self.uniqueness_length
    }

    fn is_inner_short_edge(
        &self,
        graph: &PositionGraph,
        component: &BTreeSet<VertexId>,
        edge: EdgeId,
    ) -> bool {
        !self.is_unique(graph, edge)
            && component.contains(&graph.edge_start(edge))
            && component.contains(&graph.edge_end(edge))
    }

    fn process_short_edge(
        &self,
        graph: &PositionGraph,
        flow: &mut FlowGraph,
        component: &BTreeSet<VertexId>,
        edge: EdgeId,
    ) {
        if self.is_inner_short_edge(graph, component, edge) {
            flow.add_edge(graph.edge_start(edge), graph.edge_end(edge), 10_000);
        }
    }

    fn process_source(&self, graph: &PositionGraph, flow: &mut FlowGraph, edge: EdgeId) {
        if self.is_plausible(graph, edge) || self.is_unique(graph, edge) {
            flow.add_source(graph.edge_end(edge), 1);
        }
    }

    fn process_sink(&self, graph: &PositionGraph, flow: &mut FlowGraph, edge: EdgeId) {
        if self.is_plausible(graph, edge) || self.is_unique(graph, edge) {
            flow.add_sink(graph.edge_start(edge), 1);
        }
    }

    fn construct_flow_graph(
        &self,
        graph: &PositionGraph,
        flow: &mut FlowGraph,
        component: &BTreeSet<VertexId>,
    ) {
        for &vertex in component {
            flow.add_vertex(vertex);
        }
        for &vertex in component {
            for edge in graph.outgoing_edges(vertex) {
                self.process_short_edge(graph, flow, component, edge);
                self.process_sink(graph, flow, edge);
            }
            for edge in graph.incoming_edges(vertex) {
                self.process_source(graph, flow, edge);
            }
        }
    }

    pub fn process(&self, graph: &mut Graph) -> bool {
        let mut splitter = long_edges_exclusive_splitter(self.uniqueness_length);
        while let Some(vertices) = splitter
            .next(graph)
            .map(|component| component.vertices().clone())
        {
            let mut flow = FlowGraph::new();
            self.construct_flow_graph(graph, &mut flow, &vertices);
            MaxFlowFinder::new(&mut flow).find();
            if !Self::check_complete_flow(&flow) {
                continue;
            }

            let colouring = StronglyConnectedComponentFinder::new(&flow).colour_components();
            let unused = self.collect_unused_edges(graph, &vertices, &flow, &colouring);
            ComponentRemover::new(graph, None).delete_component(unused, false);
        }
        compress_all_vertices(graph, 1, true);
        clean_isolated_vertices(graph, 1);
        false
    }
}
