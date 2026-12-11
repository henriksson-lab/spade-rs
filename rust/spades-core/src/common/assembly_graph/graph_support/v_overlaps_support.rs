// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::{Arc, Weak};

use crate::common::assembly_graph::core::{
    action_handlers::{ActionHandler, GraphActionHandler},
    debruijn_data::DeBruijnDataMaster,
    graph::{EdgeId, Graph, LinkEndpoints, VertexId},
    graph_core::GraphCore,
    observable_graph::HandlerId,
};

/// Keeps complex-overlap vertex links synchronized with graph deletions
/// for the lifetime of this registration.
#[must_use = "retain the overlap handler while graph deletion cleanup is needed"]
pub struct OverlapHandler {
    _registration: Arc<OverlapRegistration>,
    handler_id: HandlerId,
}

impl OverlapHandler {
    pub fn new(graph: &mut Graph) -> Self {
        let registration = Arc::new(OverlapRegistration {
            endpoints: graph.observe_link_endpoints(),
        });
        let handler_id = graph.add_action_handler(GraphActionHandler::new(
            "OverlapHandler",
            OverlapObserver(Arc::downgrade(&registration)),
        ));
        Self {
            _registration: registration,
            handler_id,
        }
    }

    pub fn handler_id(&self) -> HandlerId {
        self.handler_id
    }
}

struct OverlapRegistration {
    endpoints: Arc<LinkEndpoints>,
}

struct OverlapObserver(Weak<OverlapRegistration>);

impl ActionHandler<DeBruijnDataMaster> for OverlapObserver {
    fn is_alive(&self) -> bool {
        self.0.strong_count() > 0
    }

    fn handle_delete_vertex(
        &mut self,
        graph: &mut GraphCore<DeBruijnDataMaster>,
        vertex: VertexId,
    ) {
        let data = graph.vertex_data_mut(vertex);
        if data.has_complex_overlap() {
            data.clear_links();
        }
    }

    fn handle_delete_edge(&mut self, graph: &mut GraphCore<DeBruijnDataMaster>, edge: EdgeId) {
        let Some(registration) = self.0.upgrade() else {
            return;
        };
        let end = graph.edge_end(edge);
        let start = graph.edge_start(edge);
        let endpoints = registration
            .endpoints
            .read()
            .expect("overlap link endpoints");
        if graph.contains_vertex(end) && graph.vertex_data(end).has_complex_overlap() {
            graph
                .vertex_data_mut(end)
                .links_mut()
                .retain(|id| endpoints[id].0 != edge);
        }
        if graph.contains_vertex(start) && graph.vertex_data(start).has_complex_overlap() {
            graph
                .vertex_data_mut(start)
                .links_mut()
                .retain(|id| endpoints[id].1 != edge);
        }
    }
}
