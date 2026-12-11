// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::graph_core::{DataMaster, EdgeId, VertexId};
use super::observable_graph::ObservableGraph;

pub struct ConstructionHelper<'a, M: DataMaster> {
    graph: &'a mut ObservableGraph<M>,
}

impl<'a, M: DataMaster> ConstructionHelper<'a, M> {
    pub fn new(graph: &'a mut ObservableGraph<M>) -> Self {
        Self { graph }
    }

    pub fn graph(&mut self) -> &mut ObservableGraph<M> {
        self.graph
    }

    pub fn master(&self) -> &M {
        self.graph.master()
    }

    pub fn master_mut(&mut self) -> &mut M {
        self.graph.core_mut().master_mut()
    }

    pub fn add_edge(&mut self, data: M::EdgeData, id: EdgeId, conjugate: EdgeId) -> EdgeId {
        self.graph.add_detached_edge(data, id, conjugate)
    }

    pub fn link_incoming_edge(&mut self, vertex: VertexId, edge: EdgeId) {
        debug_assert_eq!(self.graph.edge_end(edge), VertexId::NONE);
        let conjugate_vertex = self.graph.conjugate_vertex(vertex);
        let conjugate_edge = self.graph.conjugate_edge(edge);
        self.graph
            .core_mut()
            .add_outgoing_edge(conjugate_vertex, conjugate_edge);
        self.graph.core_mut().set_edge_end(edge, vertex);
    }

    pub fn link_outgoing_edge(&mut self, vertex: VertexId, edge: EdgeId) {
        let conjugate_edge = self.graph.conjugate_edge(edge);
        debug_assert_eq!(self.graph.edge_end(conjugate_edge), VertexId::NONE);
        let conjugate_vertex = self.graph.conjugate_vertex(vertex);
        self.graph.core_mut().add_outgoing_edge(vertex, edge);
        self.graph
            .core_mut()
            .set_edge_end(conjugate_edge, conjugate_vertex);
    }

    pub fn link_edges(&mut self, first: EdgeId, second: EdgeId) {
        let first_end = self.graph.edge_end(first);
        let second_start = self.graph.edge_start(second);
        let incoming: Vec<_> = self.graph.incoming_edges(second_start).collect();
        let outgoing: Vec<_> = self.graph.outgoing_edges(second_start).collect();
        let first_conjugate = self.graph.conjugate_vertex(first_end);
        let second_conjugate = self.graph.conjugate_vertex(second_start);
        for edge in incoming {
            let conjugate_edge = self.graph.conjugate_edge(edge);
            self.delete_link(second_conjugate, conjugate_edge);
            self.link_outgoing_edge(first_conjugate, conjugate_edge);
        }
        for edge in outgoing {
            self.delete_link(second_start, edge);
            self.link_outgoing_edge(first_end, edge);
        }
    }

    pub fn delete_link(&mut self, vertex: VertexId, edge: EdgeId) {
        let removed = self.graph.core_mut().remove_outgoing_edge(vertex, edge);
        debug_assert!(removed);
        let conjugate_edge = self.graph.conjugate_edge(edge);
        self.graph
            .core_mut()
            .set_edge_end(conjugate_edge, VertexId::NONE);
    }

    pub fn delete_unlinked_edge(&mut self, edge: EdgeId) {
        let conjugate = self.graph.conjugate_edge(edge);
        self.graph.core_mut().destroy_edge(edge, conjugate);
    }

    pub fn delete_unlinked_vertex(&mut self, vertex: VertexId) {
        self.graph.core_mut().hidden_delete_vertex(vertex);
    }

    pub fn create_vertex(&mut self, data: M::VertexData, id1: VertexId, id2: VertexId) -> VertexId {
        self.graph.core_mut().hidden_add_vertex(data, id1, id2)
    }

    pub fn create_vertex_pair(
        &mut self,
        data: M::VertexData,
        cdata: M::VertexData,
        id1: VertexId,
        id2: VertexId,
    ) -> VertexId {
        self.graph
            .core_mut()
            .create_vertex_pair(data, cdata, id1, id2)
    }
}

impl<M: DataMaster + Clone> ConstructionHelper<'_, M>
where
    M::VertexData: Clone,
    M::EdgeData: Clone,
{
    fn maybe_add_vertex(&self, clone: &mut ObservableGraph<M>, id: VertexId) {
        if clone.contains_vertex(id) {
            return;
        }
        let conjugate = self.graph.conjugate_vertex(id);
        let new_id = clone.core_mut().create_vertex_pair(
            self.graph.vertex_data(id).clone(),
            self.graph.vertex_data(conjugate).clone(),
            id,
            conjugate,
        );
        debug_assert_eq!(new_id, id);
        debug_assert_eq!(clone.conjugate_vertex(new_id), conjugate);
    }

    pub fn clone_graph(&self) -> ObservableGraph<M> {
        self.component(self.graph.edges())
    }

    pub fn component(&self, edges: impl IntoIterator<Item = EdgeId>) -> ObservableGraph<M> {
        let mut clone = ObservableGraph::new(self.master().clone());
        clone.reserve(self.graph.vreserved(), self.graph.ereserved());

        for edge in edges {
            if clone.contains_edge(edge) {
                continue;
            }
            let start = self.graph.edge_start(edge);
            let end = self.graph.edge_end(edge);
            self.maybe_add_vertex(&mut clone, start);
            self.maybe_add_vertex(&mut clone, end);
            let conjugate = self.graph.conjugate_edge(edge);
            let new_id = clone.add_edge(
                start,
                end,
                self.graph.edge_data(edge).clone(),
                edge,
                conjugate,
            );
            debug_assert_eq!(new_id, edge);
            debug_assert_eq!(clone.conjugate_edge(new_id), conjugate);
        }
        clone
    }
}
