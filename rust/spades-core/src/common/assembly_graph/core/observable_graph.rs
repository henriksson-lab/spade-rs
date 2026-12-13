// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::println;

use std::collections::BTreeSet;
use std::hash::Hash;
use std::ops::Deref;

use super::action_handlers::{
    GraphActionHandler, GraphEvent, HandlerApplier, PairedHandlerApplier,
};
use super::construction_helper::ConstructionHelper;
use super::directions::DirectedGraph;
use super::graph_core::{DataMaster, EdgeId, GraphCore, VertexId};
use super::graph_iterators::{SmartEdgeIterator, SmartVertexIterator};

pub trait GraphOperations: DataMaster {
    fn overlap(&self, data: &Self::VertexData) -> u32;
    fn merge_data(
        &self,
        edges: &[&Self::EdgeData],
        overlaps: &[u32],
        safe_merging: bool,
    ) -> Self::EdgeData;
    fn split_data(
        &self,
        edge: &Self::EdgeData,
        position: usize,
        self_conjugate: bool,
    ) -> (Self::VertexData, Self::EdgeData, Self::EdgeData);
    fn glue_data(&self, first: &Self::EdgeData, second: &Self::EdgeData) -> Self::EdgeData;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct HandlerId(usize);

pub struct ObservableGraph<M: DataMaster> {
    core: GraphCore<M>,
    handlers: Vec<(HandlerId, GraphActionHandler<M>)>,
    next_handler_id: usize,
    applier: PairedHandlerApplier,
}

impl<M: DataMaster> ObservableGraph<M> {
    pub fn new(master: M) -> Self {
        Self {
            core: GraphCore::new(master),
            handlers: Vec::new(),
            next_handler_id: 0,
            applier: PairedHandlerApplier,
        }
    }

    pub fn get_handler_applier(&self) -> &PairedHandlerApplier {
        &self.applier
    }

    pub fn get_construction_helper(&mut self) -> ConstructionHelper<'_, M> {
        ConstructionHelper::new(self)
    }

    pub(crate) fn core_mut(&mut self) -> &mut GraphCore<M> {
        &mut self.core
    }

    pub fn reserve(&mut self, vertices: usize, edges: usize) {
        self.core.reserve(vertices, edges);
    }

    pub fn vreserve(&mut self, vertices: usize) {
        self.core.vreserve(vertices);
    }

    pub fn ereserve(&mut self, edges: usize) {
        self.core.ereserve(edges);
    }

    pub fn add_vertex(&mut self, data: M::VertexData, id1: VertexId, id2: VertexId) -> VertexId {
        let vertex = self.core.hidden_add_vertex(data, id1, id2);
        self.fire_add_vertex(vertex);
        vertex
    }

    pub fn delete_vertex(&mut self, vertex: VertexId) {
        debug_assert!(vertex.is_valid() && self.is_dead_end(vertex) && self.is_dead_start(vertex));
        self.fire_delete_vertex(vertex);
        self.core.hidden_delete_vertex(vertex);
    }

    pub fn force_delete_vertex(&mut self, vertex: VertexId) {
        self.delete_all_outgoing(vertex);
        self.delete_all_incoming(vertex);
        self.delete_vertex(vertex);
    }

    pub fn add_edge(
        &mut self,
        start: VertexId,
        end: VertexId,
        data: M::EdgeData,
        id1: EdgeId,
        id2: EdgeId,
    ) -> EdgeId {
        let edge = self.core.hidden_add_edge(start, end, data, id1, id2);
        self.fire_add_edge(edge);
        edge
    }

    pub fn add_detached_edge(&mut self, data: M::EdgeData, id1: EdgeId, id2: EdgeId) -> EdgeId {
        let edge = self.core.hidden_add_detached_edge(data, id1, id2);
        self.fire_add_edge(edge);
        edge
    }

    pub fn delete_edge(&mut self, edge: EdgeId) {
        self.fire_delete_edge(edge);
        self.core.hidden_delete_edge(edge);
    }

    pub fn delete_all_outgoing(&mut self, vertex: VertexId) {
        loop {
            let edge = self.outgoing_edges(vertex).next();
            match edge {
                Some(edge) => self.delete_edge(edge),
                None => break,
            }
        }
    }

    pub fn delete_all_incoming(&mut self, vertex: VertexId) {
        loop {
            let edge = self.incoming_edges(vertex).next();
            match edge {
                Some(edge) => self.delete_edge(edge),
                None => break,
            }
        }
    }

    pub fn edges_to_delete(&self, path: &[EdgeId]) -> Vec<EdgeId> {
        let mut edges = BTreeSet::from([path[0]]);
        for &edge in &path[1..] {
            if !edges.contains(&self.conjugate_edge(edge)) {
                edges.insert(edge);
            }
        }
        edges.into_iter().collect()
    }

    pub fn vertices_to_delete(&self, path: &[EdgeId]) -> Vec<VertexId> {
        let mut vertices = BTreeSet::new();
        for &edge in &path[1..] {
            let vertex = self.edge_start(edge);
            if !vertices.contains(&self.conjugate_vertex(vertex)) {
                vertices.insert(vertex);
            }
        }
        vertices.into_iter().collect()
    }

    pub fn add_action_handler(&mut self, handler: GraphActionHandler<M>) -> HandlerId {
        self.handlers.retain(|(_, handler)| handler.is_alive());
        let id = HandlerId(self.next_handler_id);
        self.next_handler_id = self
            .next_handler_id
            .checked_add(1)
            .expect("graph handler ID overflow");
        self.handlers.push((id, handler));
        id
    }

    pub fn remove_action_handler(&mut self, id: HandlerId) -> Option<GraphActionHandler<M>> {
        let index = self
            .handlers
            .iter()
            .position(|(existing, _)| *existing == id)?;
        Some(self.handlers.remove(index).1)
    }

    pub fn action_handler_mut(&mut self, id: HandlerId) -> Option<&mut GraphActionHandler<M>> {
        self.handlers
            .iter_mut()
            .find(|(existing, handler)| *existing == id && handler.is_alive())
            .map(|(_, handler)| handler)
    }

    pub fn action_handler(&self, id: HandlerId) -> Option<&GraphActionHandler<M>> {
        self.handlers
            .iter()
            .find(|(existing, handler)| *existing == id && handler.is_alive())
            .map(|(_, handler)| handler)
    }

    pub fn all_handlers_thread_safe(&self) -> bool {
        self.handlers.iter().all(|(_, handler)| {
            !handler.is_alive() || !handler.is_attached() || handler.is_thread_safe()
        })
    }

    pub fn print_handlers_names(&self) {
        for (_, handler) in &self.handlers {
            println!(
                "{} attached={}",
                handler.name(),
                u8::from(handler.is_attached())
            );
        }
    }

    pub fn fire_game_over(&mut self) {
        for (_, mut handler) in self.handlers.drain(..) {
            if handler.is_alive() {
                handler.handle_game_over(&mut self.core);
            }
        }
    }

    fn fire(&mut self, event: GraphEvent<'_>) {
        self.handlers.retain(|(_, handler)| handler.is_alive());
        let mut handlers = self.handlers.iter_mut();
        if matches!(
            event,
            GraphEvent::DeleteEdge(_) | GraphEvent::DeleteVertex(_)
        ) {
            while let Some((_, handler)) = handlers.next_back() {
                if handler.is_attached() {
                    self.applier
                        .apply(handler.handler_mut(), &mut self.core, event);
                }
            }
        } else {
            for (_, handler) in handlers {
                if handler.is_attached() {
                    self.applier
                        .apply(handler.handler_mut(), &mut self.core, event);
                }
            }
        }
    }

    pub fn fire_add_vertex(&mut self, vertex: VertexId) {
        self.fire(GraphEvent::AddVertex(vertex));
    }

    pub fn fire_add_edge(&mut self, edge: EdgeId) {
        self.fire(GraphEvent::AddEdge(edge));
    }

    pub fn fire_delete_vertex(&mut self, vertex: VertexId) {
        self.fire(GraphEvent::DeleteVertex(vertex));
    }

    pub fn fire_delete_edge(&mut self, edge: EdgeId) {
        self.fire(GraphEvent::DeleteEdge(edge));
    }

    pub fn fire_merge(&mut self, old: &[EdgeId], new: EdgeId) {
        self.fire(GraphEvent::Merge { old, new });
    }

    pub fn fire_glue(&mut self, new: EdgeId, first: EdgeId, second: EdgeId) {
        self.fire(GraphEvent::Glue { new, first, second });
    }

    pub fn fire_split(&mut self, old: EdgeId, first: EdgeId, second: EdgeId) {
        self.fire(GraphEvent::Split { old, first, second });
    }

    pub fn verify_all_detached(&self) -> bool {
        self.handlers
            .iter()
            .all(|(_, handler)| !handler.is_alive() || !handler.is_attached())
    }

    pub fn fire_delete_path(&mut self, edges: &[EdgeId], vertices: &[VertexId]) {
        for &edge in edges {
            self.fire_delete_edge(edge);
        }
        for &vertex in vertices {
            self.fire_delete_vertex(vertex);
        }
    }

    pub fn clear(&mut self) {
        let vertices: Vec<_> = self.canonical_vertices().collect();
        for vertex in vertices {
            self.force_delete_vertex(vertex);
        }
    }

    pub fn correct_merge_path(&self, path: &[EdgeId]) -> Vec<EdgeId> {
        for (mut i, &edge) in path.iter().enumerate() {
            if edge != self.conjugate_edge(edge) {
                continue;
            }
            let mut result = if i < path.len() - 1 - i {
                i = path.len() - 1 - i;
                path.iter()
                    .rev()
                    .map(|&edge| self.conjugate_edge(edge))
                    .collect()
            } else {
                path.to_vec()
            };
            let size = 2 * i + 1;
            for j in result.len()..size {
                result.push(self.conjugate_edge(result[size - 1 - j]));
            }
            return result;
        }
        path.to_vec()
    }
}

impl<M: DataMaster + 'static> ObservableGraph<M> {
    pub fn smart_vertex_begin(&mut self, canonical_only: bool) -> SmartVertexIterator<M> {
        SmartVertexIterator::new(self, canonical_only)
    }

    pub fn smart_vertex_begin_with_priority<P: Clone + Ord + Hash + Send + 'static>(
        &mut self,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, VertexId) -> P + Send + 'static,
    ) -> SmartVertexIterator<M, P> {
        SmartVertexIterator::with_priority(self, canonical_only, priority)
    }

    pub fn smart_edge_begin(&mut self, canonical_only: bool) -> SmartEdgeIterator<M> {
        SmartEdgeIterator::new(self, canonical_only)
    }

    pub fn smart_edge_begin_with_priority<P: Clone + Ord + Hash + Send + 'static>(
        &mut self,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, EdgeId) -> P + Send + 'static,
    ) -> SmartEdgeIterator<M, P> {
        SmartEdgeIterator::with_priority(self, canonical_only, priority)
    }
}

impl<M: GraphOperations> ObservableGraph<M> {
    pub fn compress_vertex(&mut self, vertex: VertexId) {
        if self.can_compress_vertex(vertex) {
            self.unsafe_compress_vertex(vertex);
        }
    }

    pub fn unsafe_compress_vertex(&mut self, vertex: VertexId) -> EdgeId {
        debug_assert!(self.can_compress_vertex(vertex));
        let edges = [
            self.get_unique_incoming_edge(vertex),
            self.get_unique_outgoing_edge(vertex),
        ];
        self.merge_path(&edges, true, Vec::new())
    }

    pub fn merge_path(
        &mut self,
        path: &[EdgeId],
        safe_merging: bool,
        mut overlaps: Vec<u32>,
    ) -> EdgeId {
        assert!(!path.is_empty());
        debug_assert!(
            path.iter()
                .enumerate()
                .all(|(i, edge)| !path[i + 1..].contains(edge))
        );
        let corrected = self.correct_merge_path(path);
        let start = self.edge_start(corrected[0]);
        let end = self.edge_end(corrected[corrected.len() - 1]);
        if overlaps.is_empty() {
            for pair in corrected.windows(2) {
                let vertex = self.edge_end(pair[0]);
                debug_assert_eq!(vertex, self.edge_start(pair[1]));
                overlaps.push(self.master().overlap(self.vertex_data(vertex)));
            }
        }
        let data: Vec<_> = corrected.iter().map(|&edge| self.edge_data(edge)).collect();
        let data = self.master().merge_data(&data, &overlaps, safe_merging);
        let new_edge = self
            .core
            .hidden_add_edge(start, end, data, EdgeId::NONE, EdgeId::NONE);
        self.fire_merge(&corrected, new_edge);
        let edges = self.edges_to_delete(&corrected);
        let vertices = self.vertices_to_delete(&corrected);
        self.fire_delete_path(&edges, &vertices);
        self.fire_add_edge(new_edge);
        self.core.hidden_delete_path(&edges, &vertices);
        new_edge
    }

    pub fn split_edge(&mut self, edge: EdgeId, position: usize) -> (EdgeId, EdgeId) {
        let self_conjugate = edge == self.conjugate_edge(edge);
        let length = self.edge_length(edge);
        debug_assert!(
            position > 0
                && position
                    < if self_conjugate {
                        length / 2 + 1
                    } else {
                        length
                    }
        );
        let (vertex_data, first, second) =
            self.master()
                .split_data(self.edge_data(edge), position, self_conjugate);
        let start = self.edge_start(edge);
        let end = self.edge_end(edge);
        let vertex = self
            .core
            .hidden_add_vertex(vertex_data, VertexId::NONE, VertexId::NONE);
        let first = self
            .core
            .hidden_add_edge(start, vertex, first, EdgeId::NONE, EdgeId::NONE);
        let end = if self_conjugate {
            self.conjugate_vertex(vertex)
        } else {
            end
        };
        let second = self
            .core
            .hidden_add_edge(vertex, end, second, EdgeId::NONE, EdgeId::NONE);
        debug_assert!(!self_conjugate || second == self.conjugate_edge(second));
        self.fire_split(edge, first, second);
        self.fire_delete_edge(edge);
        self.fire_add_vertex(vertex);
        self.fire_add_edge(first);
        self.fire_add_edge(second);
        self.core.hidden_delete_edge(edge);
        (first, second)
    }

    pub fn glue_edges(&mut self, first: EdgeId, second: EdgeId) -> EdgeId {
        let start = self.edge_start(second);
        let end = self.edge_end(second);
        let data = self
            .master()
            .glue_data(self.edge_data(first), self.edge_data(second));
        let new_edge = self
            .core
            .hidden_add_edge(start, end, data, EdgeId::NONE, EdgeId::NONE);
        self.fire_glue(new_edge, first, second);
        self.fire_delete_edge(first);
        self.fire_delete_edge(second);
        self.fire_add_edge(new_edge);
        let start = self.edge_start(first);
        let end = self.edge_end(first);
        self.core.hidden_delete_edge(first);
        self.core.hidden_delete_edge(second);
        for vertex in [start, end] {
            if self.contains_vertex(vertex)
                && self.is_dead_start(vertex)
                && self.is_dead_end(vertex)
            {
                self.delete_vertex(vertex);
            }
        }
        new_edge
    }
}

impl<M: DataMaster> Deref for ObservableGraph<M> {
    type Target = GraphCore<M>;

    fn deref(&self) -> &Self::Target {
        &self.core
    }
}

impl<M: DataMaster> Drop for ObservableGraph<M> {
    fn drop(&mut self) {
        self.fire_game_over();
    }
}

impl<M: DataMaster> DirectedGraph for ObservableGraph<M> {
    type EdgeId = EdgeId;
    type VertexId = VertexId;

    fn out_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.outgoing_edges(vertex)
    }

    fn in_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.incoming_edges(vertex)
    }

    fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.core.outgoing_edge_count(vertex)
    }

    fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.core.incoming_edge_count(vertex)
    }

    fn edge_start(&self, edge: EdgeId) -> VertexId {
        self.core.edge_start(edge)
    }

    fn edge_end(&self, edge: EdgeId) -> VertexId {
        self.core.edge_end(edge)
    }
}
