// All rights reserved. See upstream LICENSE for details.

use std::{
    collections::HashMap,
    sync::{Arc, Mutex, Weak},
};

use crate::common::assembly_graph::core::{
    action_handlers::{ActionHandler, GraphActionHandler},
    graph_core::{DataMaster, EdgeId, GraphCore},
    observable_graph::{HandlerId, ObservableGraph},
};

#[derive(Default)]
struct UsedEdges {
    storage: HashMap<EdgeId, usize>,
    banned_bases: usize,
}

pub struct UsedEdgeHandler {
    edges: Arc<Mutex<UsedEdges>>,
    handler: HandlerId,
}

impl UsedEdgeHandler {
    pub fn new<M: DataMaster>(
        graph: &mut ObservableGraph<M>,
        storage: HashMap<EdgeId, usize>,
    ) -> Self {
        let edges = Arc::new(Mutex::new(UsedEdges {
            banned_bases: storage.values().sum(),
            storage,
        }));
        let handler = graph.add_action_handler(GraphActionHandler::new(
            "UsedEdgeHandler",
            UsedEdgeObserver {
                edges: Arc::downgrade(&edges),
            },
        ));
        Self { edges, handler }
    }

    pub fn add_used<M: DataMaster>(&self, graph: &GraphCore<M>, edge: EdgeId) {
        let mut edges = self.edges.lock().expect("used edges");
        let length = graph.edge_length(edge);
        let previous = edges.storage.insert(edge, length).unwrap_or_default();
        assert!(length >= previous);
        edges.banned_bases += length - previous;
    }

    pub fn get_used_length(&self, edge: EdgeId) -> usize {
        self.edges
            .lock()
            .expect("used edges")
            .storage
            .get(&edge)
            .copied()
            .unwrap_or_default()
    }

    pub fn size(&self) -> usize {
        self.edges.lock().expect("used edges").banned_bases
    }

    pub fn detach<M: DataMaster>(self, graph: &mut ObservableGraph<M>) -> HashMap<EdgeId, usize> {
        graph.remove_action_handler(self.handler);
        std::mem::take(&mut self.edges.lock().expect("used edges").storage)
    }
}

struct UsedEdgeObserver {
    edges: Weak<Mutex<UsedEdges>>,
}

impl<M: DataMaster> ActionHandler<M> for UsedEdgeObserver {
    fn is_alive(&self) -> bool {
        self.edges.strong_count() > 0
    }

    fn handle_add_edge(&mut self, _: &mut GraphCore<M>, edge: EdgeId) {
        if let Some(state) = self.edges.upgrade() {
            state
                .lock()
                .expect("used edges")
                .storage
                .entry(edge)
                .or_insert(0);
        }
    }

    fn handle_delete_edge(&mut self, _: &mut GraphCore<M>, edge: EdgeId) {
        if let Some(state) = self.edges.upgrade() {
            state.lock().expect("used edges").storage.remove(&edge);
        }
    }

    fn handle_merge(&mut self, _: &mut GraphCore<M>, old: &[EdgeId], new: EdgeId) {
        if let Some(state) = self.edges.upgrade() {
            let mut state = state.lock().expect("used edges");
            let sum = old.iter().filter_map(|edge| state.storage.get(edge)).sum();
            state.storage.insert(new, sum);
        }
    }

    fn handle_glue(&mut self, _: &mut GraphCore<M>, _: EdgeId, _: EdgeId, _: EdgeId) {
        panic!("used edge tracking does not support graph gluing");
    }

    fn handle_split(&mut self, _: &mut GraphCore<M>, _: EdgeId, _: EdgeId, _: EdgeId) {
        panic!("used edge tracking does not support graph splitting");
    }
}
