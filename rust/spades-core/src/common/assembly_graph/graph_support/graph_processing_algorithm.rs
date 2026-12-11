// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::hash::Hash;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::basic_edge_conditions::EdgeCondition;
use super::edge_removal::{EdgeRemovalHandler, EdgeRemover};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

pub type EdgeRemovalHandlerF<'a> = EdgeRemovalHandler<'a>;

pub struct EdgeProcessingAlgorithm {
    conjugate_symmetry: bool,
}

impl EdgeProcessingAlgorithm {
    pub fn new(conjugate_symmetry: bool) -> Self {
        Self { conjugate_symmetry }
    }

    pub fn run<P>(
        &self,
        graph: &mut Graph,
        priority: impl Fn(&PositionGraph, EdgeId) -> P + Send + 'static,
        proceed_condition: impl EdgeCondition,
        mut process_edge: impl FnMut(&mut Graph, EdgeId) -> bool,
    ) -> bool
    where
        P: Clone + Ord + Hash + Send + 'static,
    {
        let iterator = graph.smart_edge_begin_with_priority(self.conjugate_symmetry, priority);
        let mut triggered = false;
        while let Some(edge) = iterator.current() {
            if !proceed_condition.check(graph, edge) {
                break;
            }
            triggered |= process_edge(graph, edge);
            iterator.advance();
        }
        graph.remove_action_handler(iterator.handler_id());
        triggered
    }
}

pub struct CountingCallback {
    report_on_destruction: bool,
    count: AtomicUsize,
}

impl CountingCallback {
    pub fn new(report_on_destruction: bool) -> Self {
        Self {
            report_on_destruction,
            count: AtomicUsize::new(0),
        }
    }

    pub fn handle_delete(&self, _edge: EdgeId) {
        self.count.fetch_add(1, Ordering::Relaxed);
    }

    pub fn report(&self) -> usize {
        self.count.swap(0, Ordering::Relaxed)
    }
}

impl Drop for CountingCallback {
    fn drop(&mut self) {
        if self.report_on_destruction {
            self.report();
        }
    }
}

pub fn add_counting_callback<'a>(
    counting_callback: &'a CountingCallback,
    mut handler: Option<&'a mut EdgeRemovalHandlerF<'a>>,
) -> impl FnMut(&PositionGraph, EdgeId) + 'a {
    move |graph, edge| {
        if let Some(handler) = &mut handler {
            handler(graph, edge);
        }
        counting_callback.handle_delete(edge);
    }
}

pub struct EdgeRemovingAlgorithm<C> {
    base: EdgeProcessingAlgorithm,
    remove_condition: C,
}

impl<C: EdgeCondition> EdgeRemovingAlgorithm<C> {
    pub fn new(remove_condition: C, conjugate_symmetry: bool) -> Self {
        Self {
            base: EdgeProcessingAlgorithm::new(conjugate_symmetry),
            remove_condition,
        }
    }

    pub fn process_edge(
        &self,
        graph: &mut Graph,
        edge: EdgeId,
        removal_handler: Option<&mut EdgeRemovalHandlerF<'_>>,
    ) -> bool {
        if self.remove_condition.check(graph, edge) {
            EdgeRemover::new(graph, removal_handler).delete_edge(edge);
            return true;
        }
        false
    }

    pub fn run<P>(
        &self,
        graph: &mut Graph,
        priority: impl Fn(&PositionGraph, EdgeId) -> P + Send + 'static,
        proceed_condition: impl EdgeCondition,
        mut removal_handler: Option<&mut EdgeRemovalHandlerF<'_>>,
    ) -> bool
    where
        P: Clone + Ord + Hash + Send + 'static,
    {
        self.base
            .run(graph, priority, proceed_condition, |graph, edge| {
                self.process_edge(graph, edge, removal_handler.as_deref_mut())
            })
    }
}
