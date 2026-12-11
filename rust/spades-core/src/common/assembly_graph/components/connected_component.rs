// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, Weak};

use super::super::core::action_handlers::{ActionHandler, GraphActionHandler};
use super::super::core::debruijn_data::DeBruijnDataMaster;
use super::super::core::graph_core::{EdgeId, GraphCore};
use super::super::core::observable_graph::{HandlerId, ObservableGraph};

type Graph = GraphCore<DeBruijnDataMaster>;
type ComponentCache = Mutex<Option<Arc<ConnectedComponents>>>;

#[derive(Default)]
pub struct ConnectedComponents {
    pub component_ids: BTreeMap<EdgeId, usize>,
    pub component_edges_quantity: BTreeMap<usize, usize>,
    pub component_total_len: BTreeMap<usize, usize>,
}

/// Lazily labels components of a conjugate graph. One counter belongs to one
/// graph. It can optionally observe that graph for cache invalidation.
#[derive(Default)]
pub struct ConnectedComponentCounter {
    cache: Arc<ComponentCache>,
}

impl ConnectedComponentCounter {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn attach(&self, graph: &mut ObservableGraph<DeBruijnDataMaster>) -> HandlerId {
        *self.cache.lock().expect("component cache lock is poisoned") = None;
        graph.add_action_handler(GraphActionHandler::new(
            "ConnectedComponentCounter",
            ComponentInvalidator {
                cache: Arc::downgrade(&self.cache),
            },
        ))
    }

    pub fn calculate_components(&self, graph: &Graph) -> Arc<ConnectedComponents> {
        let components = Arc::new(Self::collect_components(graph));
        *self.cache.lock().expect("component cache lock is poisoned") = Some(components.clone());
        components
    }

    pub fn get_component(&self, graph: &Graph, edge: EdgeId) -> usize {
        *self
            .components(graph)
            .component_ids
            .get(&edge)
            .expect("edge is not in a connected graph component")
    }

    pub fn is_filled(&self) -> bool {
        self.cache
            .lock()
            .expect("component cache lock is poisoned")
            .as_ref()
            .is_some_and(|components| !components.component_ids.is_empty())
    }

    pub fn components(&self, graph: &Graph) -> Arc<ConnectedComponents> {
        self.cache
            .lock()
            .expect("component cache lock is poisoned")
            .get_or_insert_with(|| Arc::new(Self::collect_components(graph)))
            .clone()
    }

    fn collect_components(graph: &Graph) -> ConnectedComponents {
        let mut component_ids = BTreeMap::new();
        let mut to_sort = Vec::new();
        for edge in graph.edges() {
            if component_ids.contains_key(&edge) {
                continue;
            }

            let mut next = vec![edge];
            let mut used = BTreeSet::from([edge]);
            let mut length = 0_usize;
            while let Some(current) = next.pop() {
                length = length.wrapping_add(graph.edge_length(current));
                let neighbours = std::iter::once(graph.conjugate_edge(current))
                    .chain(graph.incident_edges(graph.edge_start(current)))
                    .chain(graph.incident_edges(graph.edge_end(current)));
                for neighbour in neighbours {
                    if used.insert(neighbour) {
                        next.push(neighbour);
                    }
                }
            }

            let component_id = to_sort.len();
            for edge in used {
                component_ids.insert(edge, component_id);
            }
            to_sort.push((length, component_id));
        }

        // Upstream ranks both the total length and the discovery ID in descending order.
        to_sort.sort_unstable_by(|a, b| b.cmp(a));
        let mut permutation = vec![0; to_sort.len()];
        let mut components = ConnectedComponents::default();
        for (rank, (length, component_id)) in to_sort.into_iter().enumerate() {
            permutation[component_id] = rank;
            components.component_total_len.insert(rank, length);
        }
        for (edge, component_id) in component_ids {
            let rank = permutation[component_id];
            components.component_ids.insert(edge, rank);
            *components.component_edges_quantity.entry(rank).or_default() += 1;
        }
        components
    }
}

struct ComponentInvalidator {
    cache: Weak<ComponentCache>,
}

impl ComponentInvalidator {
    fn invalidate(&self) {
        if let Some(cache) = self.cache.upgrade() {
            *cache.lock().expect("component cache lock is poisoned") = None;
        }
    }
}

impl ActionHandler<DeBruijnDataMaster> for ComponentInvalidator {
    fn is_alive(&self) -> bool {
        self.cache.strong_count() != 0
    }

    fn handle_game_over(&mut self, _graph: &mut Graph) {
        self.invalidate();
    }

    fn handle_add_edge(&mut self, _graph: &mut Graph, _edge: EdgeId) {
        self.invalidate();
    }

    fn handle_delete_edge(&mut self, _graph: &mut Graph, _edge: EdgeId) {
        self.invalidate();
    }

    fn handle_merge(&mut self, _graph: &mut Graph, _old: &[EdgeId], _new: EdgeId) {
        self.invalidate();
    }

    fn handle_glue(&mut self, _graph: &mut Graph, _new: EdgeId, _first: EdgeId, _second: EdgeId) {
        self.invalidate();
    }

    fn handle_split(&mut self, _graph: &mut Graph, _old: EdgeId, _first: EdgeId, _second: EdgeId) {
        self.invalidate();
    }

    fn is_thread_safe(&self) -> bool {
        true
    }
}
