// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, VecDeque};

use crate::common::assembly_graph::components::graph_component::GraphComponent;
use crate::common::assembly_graph::core::graph::VertexId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::sequence::range::Range;

pub struct DominatedSetFinder<'a> {
    graph: &'a PositionGraph,
    start_vertex: VertexId,
    max_length: usize,
    max_count: usize,
    count: usize,
    dominated: BTreeMap<VertexId, Range>,
}

impl<'a> DominatedSetFinder<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        vertex: VertexId,
        max_length: usize,
        max_count: usize,
    ) -> Self {
        Self {
            graph,
            start_vertex: vertex,
            max_length,
            max_count,
            count: 0,
            dominated: BTreeMap::new(),
        }
    }

    fn check_can_be_processed(&self, vertex: VertexId) -> bool {
        self.graph
            .incoming_edges(vertex)
            .all(|edge| self.dominated.contains_key(&self.graph.edge_start(edge)))
    }

    fn update_can_be_processed(&self, vertex: VertexId, can_be_processed: &mut VecDeque<VertexId>) {
        for edge in self.graph.outgoing_edges(vertex) {
            let neighbor = self.graph.edge_end(edge);
            if self.check_can_be_processed(neighbor) {
                can_be_processed.push_back(neighbor);
            }
        }
    }

    fn neighbor_distance_range(&self, vertex: VertexId, dominated_only: bool) -> Range {
        assert!(self.graph.incoming_edge_count(vertex) > 0);
        assert!(!dominated_only || self.check_can_be_processed(vertex));
        let mut min = usize::MAX;
        let mut max = 0;
        for edge in self.graph.incoming_edges(vertex) {
            if let Some(&range) = self.dominated.get(&self.graph.edge_start(edge)) {
                let mut range = range;
                range.shift(self.graph.edge_length(edge) as i32);
                min = min.min(range.start_pos);
                max = max.max(range.end_pos);
            }
        }
        assert!(max > 0 && min < usize::MAX && min <= max);
        Range::new(min, max)
    }

    fn check_no_edge_to_start(&self, vertex: VertexId) -> bool {
        self.graph
            .outgoing_edges(vertex)
            .all(|edge| self.graph.edge_end(edge) != self.start_vertex)
    }

    pub fn fill_dominated(&mut self) -> bool {
        self.dominated
            .entry(self.start_vertex)
            .or_insert(Range::new(0, 0));
        self.count += 1;
        let mut can_be_processed = VecDeque::new();
        self.update_can_be_processed(self.start_vertex, &mut can_be_processed);
        while let Some(vertex) = can_be_processed.pop_front() {
            self.count += 1;
            if self.count > self.max_count {
                return false;
            }
            let range = self.neighbor_distance_range(vertex, true);
            if range.start_pos > self.max_length {
                return false;
            }
            if self.check_no_edge_to_start(vertex) {
                self.dominated.entry(vertex).or_insert(range);
                self.update_can_be_processed(vertex, &mut can_be_processed);
            }
        }
        true
    }

    pub fn dominated(&self) -> &BTreeMap<VertexId, Range> {
        &self.dominated
    }

    pub fn as_graph_component(&self) -> GraphComponent<'a, PositionGraph> {
        GraphComponent::from_vertices(self.graph, self.dominated.keys(), false, "")
    }

    pub fn count_border(&self) -> BTreeMap<VertexId, Range> {
        let mut border = BTreeMap::new();
        // Upstream starts traversal from the keys of the newly created border.
        let vertices: Vec<_> = border.keys().copied().collect();
        for vertex in vertices {
            for edge in self.graph.outgoing_edges(vertex) {
                let end = self.graph.edge_end(edge);
                if !self.dominated.contains_key(&end) {
                    border.insert(end, self.neighbor_distance_range(end, false));
                }
            }
        }
        border
    }
}
