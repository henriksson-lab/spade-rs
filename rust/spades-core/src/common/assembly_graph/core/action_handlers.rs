// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::graph_core::{DataMaster, EdgeId, GraphCore, VertexId};

/// Hooks for graph updates. High-level hooks run while the old and new graph
/// objects are both available, before the corresponding low-level hooks.
pub trait ActionHandler<M: DataMaster> {
    fn handle_game_over(&mut self, _graph: &mut GraphCore<M>) {}
    fn handle_add_vertex(&mut self, _graph: &mut GraphCore<M>, _vertex: VertexId) {}
    fn handle_add_edge(&mut self, _graph: &mut GraphCore<M>, _edge: EdgeId) {}
    fn handle_delete_vertex(&mut self, _graph: &mut GraphCore<M>, _vertex: VertexId) {}
    fn handle_delete_edge(&mut self, _graph: &mut GraphCore<M>, _edge: EdgeId) {}
    fn handle_merge(&mut self, _graph: &mut GraphCore<M>, _old: &[EdgeId], _new: EdgeId) {}
    fn handle_glue(
        &mut self,
        _graph: &mut GraphCore<M>,
        _new: EdgeId,
        _first: EdgeId,
        _second: EdgeId,
    ) {
    }
    fn handle_split(
        &mut self,
        _graph: &mut GraphCore<M>,
        _old: EdgeId,
        _first: EdgeId,
        _second: EdgeId,
    ) {
    }

    fn is_thread_safe(&self) -> bool {
        false
    }

    fn is_alive(&self) -> bool {
        true
    }
}

/// Owned registration. The graph is supplied at callback time so handlers can
/// access it without storing a pointer into the owning graph.
pub struct GraphActionHandler<M: DataMaster> {
    name: String,
    attached: bool,
    handler: Box<dyn ActionHandler<M> + Send>,
}

impl<M: DataMaster> GraphActionHandler<M> {
    pub fn new(name: impl Into<String>, handler: impl ActionHandler<M> + Send + 'static) -> Self {
        Self {
            name: name.into(),
            attached: true,
            handler: Box::new(handler),
        }
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn is_attached(&self) -> bool {
        self.attached
    }

    pub fn attach(&mut self) {
        debug_assert!(!self.attached);
        self.attached = true;
    }

    pub fn detach(&mut self) {
        debug_assert!(self.attached);
        self.attached = false;
    }

    pub fn is_thread_safe(&self) -> bool {
        self.handler.is_thread_safe()
    }

    pub fn is_alive(&self) -> bool {
        self.handler.is_alive()
    }

    pub(crate) fn handler_mut(&mut self) -> &mut dyn ActionHandler<M> {
        self.handler.as_mut()
    }

    pub(crate) fn handle_game_over(&mut self, graph: &mut GraphCore<M>) {
        self.handler.handle_game_over(graph);
        self.attached = false;
    }
}

#[derive(Clone, Copy)]
pub enum GraphEvent<'a> {
    GameOver,
    AddVertex(VertexId),
    AddEdge(EdgeId),
    DeleteVertex(VertexId),
    DeleteEdge(EdgeId),
    Merge {
        old: &'a [EdgeId],
        new: EdgeId,
    },
    Glue {
        new: EdgeId,
        first: EdgeId,
        second: EdgeId,
    },
    Split {
        old: EdgeId,
        first: EdgeId,
        second: EdgeId,
    },
}

pub trait HandlerApplier<M: DataMaster> {
    fn apply(
        &self,
        handler: &mut dyn ActionHandler<M>,
        graph: &mut GraphCore<M>,
        event: GraphEvent<'_>,
    );
}

pub struct SimpleHandlerApplier;

impl<M: DataMaster> HandlerApplier<M> for SimpleHandlerApplier {
    fn apply(
        &self,
        handler: &mut dyn ActionHandler<M>,
        graph: &mut GraphCore<M>,
        event: GraphEvent<'_>,
    ) {
        match event {
            GraphEvent::GameOver => handler.handle_game_over(graph),
            GraphEvent::AddVertex(vertex) => handler.handle_add_vertex(graph, vertex),
            GraphEvent::AddEdge(edge) => handler.handle_add_edge(graph, edge),
            GraphEvent::DeleteVertex(vertex) => handler.handle_delete_vertex(graph, vertex),
            GraphEvent::DeleteEdge(edge) => handler.handle_delete_edge(graph, edge),
            GraphEvent::Merge { old, new } => handler.handle_merge(graph, old, new),
            GraphEvent::Glue { new, first, second } => {
                handler.handle_glue(graph, new, first, second)
            }
            GraphEvent::Split { old, first, second } => {
                handler.handle_split(graph, old, first, second)
            }
        }
    }
}

pub struct PairedHandlerApplier;

impl PairedHandlerApplier {
    fn rc_path<M: DataMaster>(graph: &GraphCore<M>, path: &[EdgeId]) -> Vec<EdgeId> {
        path.iter()
            .rev()
            .map(|&edge| graph.conjugate_edge(edge))
            .collect()
    }
}

impl<M: DataMaster> HandlerApplier<M> for PairedHandlerApplier {
    fn apply(
        &self,
        handler: &mut dyn ActionHandler<M>,
        graph: &mut GraphCore<M>,
        event: GraphEvent<'_>,
    ) {
        match event {
            GraphEvent::GameOver => handler.handle_game_over(graph),
            GraphEvent::AddVertex(vertex) => {
                let rc = graph.conjugate_vertex(vertex);
                handler.handle_add_vertex(graph, vertex);
                if vertex != rc {
                    handler.handle_add_vertex(graph, rc);
                }
            }
            GraphEvent::AddEdge(edge) => {
                let rc = graph.conjugate_edge(edge);
                handler.handle_add_edge(graph, edge);
                if edge != rc {
                    handler.handle_add_edge(graph, rc);
                }
            }
            GraphEvent::DeleteVertex(vertex) => {
                let rc = graph.conjugate_vertex(vertex);
                handler.handle_delete_vertex(graph, vertex);
                if vertex != rc {
                    handler.handle_delete_vertex(graph, rc);
                }
            }
            GraphEvent::DeleteEdge(edge) => {
                let rc = graph.conjugate_edge(edge);
                handler.handle_delete_edge(graph, edge);
                if edge != rc {
                    handler.handle_delete_edge(graph, rc);
                }
            }
            GraphEvent::Merge { old, new } => {
                let rc = graph.conjugate_edge(new);
                handler.handle_merge(graph, old, new);
                if new != rc {
                    let rc_path = Self::rc_path(graph, old);
                    handler.handle_merge(graph, &rc_path, rc);
                }
            }
            GraphEvent::Glue { new, first, second } => {
                let rc_first = graph.conjugate_edge(first);
                let rc_second = graph.conjugate_edge(second);
                debug_assert!(first != second && second != rc_second);
                handler.handle_glue(graph, new, first, second);
                if first != rc_first {
                    let rc_new = graph.conjugate_edge(new);
                    handler.handle_glue(graph, rc_new, rc_first, rc_second);
                }
            }
            GraphEvent::Split { old, first, second } => {
                let rc = graph.conjugate_edge(old);
                handler.handle_split(graph, old, first, second);
                if old != rc {
                    let rc_first = graph.conjugate_edge(first);
                    let rc_second = graph.conjugate_edge(second);
                    handler.handle_split(graph, rc, rc_second, rc_first);
                }
            }
        }
    }
}
