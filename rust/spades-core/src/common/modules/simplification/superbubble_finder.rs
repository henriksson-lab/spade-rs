// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};

use crate::common::assembly_graph::components::graph_component::GraphComponent;
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::math::xmath;
use crate::common::sequence::range::Range;

pub struct SuperbubbleFinder<'a> {
    graph: &'a PositionGraph,
    start_vertex: VertexId,
    max_length: usize,
    max_count: usize,
    count: usize,
    superbubble_vertices: BTreeMap<VertexId, (usize, Range)>,
    heaviest_backtrace: BTreeMap<VertexId, EdgeId>,
    end_vertex: VertexId,
}

impl<'a> SuperbubbleFinder<'a> {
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
            superbubble_vertices: BTreeMap::new(),
            heaviest_backtrace: BTreeMap::new(),
            end_vertex: VertexId::NONE,
        }
    }

    fn check_can_be_processed(&self, vertex: VertexId) -> bool {
        self.graph.incoming_edges(vertex).all(|edge| {
            self.superbubble_vertices
                .contains_key(&self.graph.edge_start(edge))
        })
    }

    fn update_can_be_processed(
        &self,
        vertex: VertexId,
        can_be_processed: &mut BTreeSet<VertexId>,
        border: &mut BTreeSet<VertexId>,
    ) {
        for edge in self.graph.outgoing_edges(vertex) {
            let neighbor = self.graph.edge_end(edge);
            if neighbor == self.start_vertex {
                assert_eq!(vertex, self.start_vertex);
                continue;
            }
            assert!(!self.superbubble_vertices.contains_key(&neighbor));
            border.insert(neighbor);
            if self.check_can_be_processed(neighbor) {
                can_be_processed.insert(neighbor);
            }
        }
    }

    fn check_no_edge_to_start(&self, vertex: VertexId) -> bool {
        self.graph
            .outgoing_edges(vertex)
            .all(|edge| self.graph.edge_end(edge) != self.start_vertex)
    }

    pub fn find_superbubble(&mut self) -> bool {
        if self.graph.outgoing_edge_count(self.start_vertex) < 2 {
            return false;
        }
        self.superbubble_vertices
            .insert(self.start_vertex, (0, Range::new(0, 0)));
        self.heaviest_backtrace
            .insert(self.start_vertex, EdgeId::NONE);
        self.count += 1;
        let mut can_be_processed = BTreeSet::new();
        let mut border = BTreeSet::new();
        self.update_can_be_processed(self.start_vertex, &mut can_be_processed, &mut border);
        while let Some(vertex) = can_be_processed.pop_first() {
            let final_vertex = border.len() == 1 && can_be_processed.is_empty();
            self.count += 1;
            if self.count > self.max_count {
                return false;
            }

            let mut min_distance = usize::MAX;
            let mut max_distance = 0;
            let mut max_weight = 0;
            let mut entry = EdgeId::NONE;
            assert!(self.graph.incoming_edge_count(vertex) > 0);
            assert!(self.check_can_be_processed(vertex));
            for edge in self.graph.incoming_edges(vertex) {
                let Some(&(weight, mut range)) =
                    self.superbubble_vertices.get(&self.graph.edge_start(edge))
                else {
                    continue;
                };
                let edge_len = self.graph.edge_length(edge);
                range.shift(edge_len as i32);
                min_distance = min_distance.min(range.start_pos);
                max_distance = max_distance.max(range.end_pos);

                let edge_weight =
                    xmath::round(edge_len as f64 * CoverageIndex.coverage(self.graph, edge))
                        as usize;
                let weight = weight.wrapping_add(edge_weight);
                if weight > max_weight {
                    max_weight = weight;
                    entry = edge;
                }
            }

            assert!(max_distance > 0 && min_distance < usize::MAX && min_distance <= max_distance);
            let range = Range::new(min_distance, max_distance);
            if range.start_pos > self.max_length {
                return false;
            }
            if !final_vertex
                && (!self.check_no_edge_to_start(vertex) || self.graph.is_dead_end(vertex))
            {
                return false;
            }

            self.superbubble_vertices
                .insert(vertex, (max_weight, range));
            self.heaviest_backtrace.insert(vertex, entry);
            border.remove(&vertex);
            if final_vertex {
                self.end_vertex = vertex;
                return true;
            }
            self.update_can_be_processed(vertex, &mut can_be_processed, &mut border);
        }
        false
    }

    pub fn bubble_vertices(&self) -> impl Iterator<Item = (VertexId, Range)> + '_ {
        self.superbubble_vertices
            .iter()
            .map(|(&vertex, &(_, range))| (vertex, range))
    }

    pub fn as_graph_component(&self) -> GraphComponent<'a, PositionGraph> {
        GraphComponent::from_vertices(self.graph, self.superbubble_vertices.keys(), false, "")
    }

    pub fn path_length_range(&self) -> Range {
        self.superbubble_vertices
            .get(&self.end_vertex)
            .map_or_else(Range::default, |&(_, range)| range)
    }

    pub fn end_vertex(&self) -> VertexId {
        self.end_vertex
    }

    pub fn heaviest_path(&self) -> Vec<EdgeId> {
        assert_ne!(self.end_vertex, VertexId::NONE);
        let mut path = Vec::new();
        let mut vertex = self.end_vertex;
        while vertex != self.start_vertex {
            let edge = self.heaviest_backtrace[&vertex];
            assert_ne!(
                edge,
                EdgeId::NONE,
                "heaviest path requires positive coverage"
            );
            path.push(edge);
            vertex = self.graph.edge_start(edge);
        }
        path.reverse();
        path
    }
}
