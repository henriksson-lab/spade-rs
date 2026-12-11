// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

pub type EdgeRemovalHandler<'a> = dyn FnMut(&PositionGraph, EdgeId) + 'a;
pub type ComponentRemovalHandler<'a> = dyn FnMut(&PositionGraph, &BTreeSet<EdgeId>) + 'a;

pub fn remove_isolated_or_compress(graph: &mut Graph, vertex: VertexId) {
    if !graph.contains_vertex(vertex) {
        return;
    }
    if graph.is_dead_start(vertex) && graph.is_dead_end(vertex) {
        graph.delete_vertex(vertex);
    } else {
        graph.compress_vertex(vertex);
    }
}

pub struct EdgeRemover<'graph, 'handler, 'context> {
    graph: &'graph mut Graph,
    removal_handler: Option<&'handler mut EdgeRemovalHandler<'context>>,
}

impl<'graph, 'handler, 'context> EdgeRemover<'graph, 'handler, 'context> {
    pub fn new(
        graph: &'graph mut Graph,
        removal_handler: Option<&'handler mut EdgeRemovalHandler<'context>>,
    ) -> Self {
        Self {
            graph,
            removal_handler,
        }
    }

    pub fn delete_edge(&mut self, edge: EdgeId) {
        let start = self.graph.edge_start(edge);
        let end = self.graph.edge_end(edge);
        self.delete_edge_no_compress(edge);
        if !self.graph.related_vertices(start, end) {
            remove_isolated_or_compress(self.graph, end);
        }
        remove_isolated_or_compress(self.graph, start);
    }

    pub fn delete_edge_no_compress(&mut self, edge: EdgeId) {
        if let Some(handler) = &mut self.removal_handler {
            handler(self.graph, edge);
        }
        self.graph.delete_edge(edge);
    }

    pub fn delete_edge_opt_compress(&mut self, edge: EdgeId, compress: bool) {
        if compress {
            self.delete_edge(edge);
        } else {
            self.delete_edge_no_compress(edge);
        }
    }
}

pub struct ComponentRemover<'graph, 'handler, 'context> {
    graph: &'graph mut Graph,
    removal_handler: Option<&'handler mut ComponentRemovalHandler<'context>>,
}

impl<'graph, 'handler, 'context> ComponentRemover<'graph, 'handler, 'context> {
    pub fn new(
        graph: &'graph mut Graph,
        removal_handler: Option<&'handler mut ComponentRemovalHandler<'context>>,
    ) -> Self {
        Self {
            graph,
            removal_handler,
        }
    }

    fn insert_if_not_conjugate<T: Ord>(elements: &mut BTreeSet<T>, element: T, conjugate: T) {
        if !elements.contains(&conjugate) {
            elements.insert(element);
        }
    }

    pub fn delete_component(
        &mut self,
        component: impl IntoIterator<Item = EdgeId>,
        alter_vertices: bool,
    ) {
        let mut edges = BTreeSet::new();
        let mut vertices = BTreeSet::new();

        for edge in component {
            Self::insert_if_not_conjugate(&mut edges, edge, self.graph.conjugate_edge(edge));
            for vertex in [self.graph.edge_start(edge), self.graph.edge_end(edge)] {
                Self::insert_if_not_conjugate(
                    &mut vertices,
                    vertex,
                    self.graph.conjugate_vertex(vertex),
                );
            }
        }

        if let Some(handler) = &mut self.removal_handler {
            handler(self.graph, &edges);
        }

        for edge in edges {
            self.graph.delete_edge(edge);
        }

        if alter_vertices {
            for vertex in vertices {
                remove_isolated_or_compress(self.graph, vertex);
            }
        }
    }
}

pub struct EdgeDisconnector<'graph, 'handler, 'context> {
    edge_remover: EdgeRemover<'graph, 'handler, 'context>,
    trim_len: usize,
}

impl<'graph, 'handler, 'context> EdgeDisconnector<'graph, 'handler, 'context> {
    pub fn new(
        graph: &'graph mut Graph,
        removal_handler: Option<&'handler mut EdgeRemovalHandler<'context>>,
        trim_len: usize,
    ) -> Self {
        assert!(trim_len > 0);
        Self {
            edge_remover: EdgeRemover::new(graph, removal_handler),
            trim_len,
        }
    }

    pub fn disconnect(&mut self, edge: EdgeId, compress: bool) -> EdgeId {
        let graph = &mut *self.edge_remover.graph;
        let length = graph.edge_length(edge);
        if length <= self.trim_len
            || (edge == graph.conjugate_edge(edge) && length <= self.trim_len.wrapping_mul(2))
        {
            let start = graph.edge_start(edge);
            let end = graph.edge_end(edge);
            self.edge_remover.delete_edge_opt_compress(edge, compress);
            let graph = &mut *self.edge_remover.graph;
            if !compress && !graph.related_vertices(start, end) {
                remove_isolated_or_compress(graph, end);
            }
            EdgeId::NONE
        } else {
            let (first, second) = graph.split_edge(edge, self.trim_len);
            self.edge_remover.delete_edge_opt_compress(first, compress);
            second
        }
    }
}
