// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::hash::{BuildHasher, Hash};
use std::iter::FusedIterator;
use std::marker::PhantomData;
use std::ops::Deref;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, Weak};

use crate::common::adt::queue_iterator::{
    DynamicQueueIteratorBase, ErasablePriorityQueueKeyDirtyHeap, ErasableQueue,
};

use super::action_handlers::{ActionHandler, GraphActionHandler};
use super::graph_core::{ConjugateIterator, DataMaster, EdgeId, GraphCore, VertexId};
use super::observable_graph::{HandlerId, ObservableGraph};

pub trait GraphElement: Copy + Ord + Hash + Send + 'static {
    fn conjugate<M: DataMaster>(graph: &GraphCore<M>, id: Self) -> Self;

    fn from_vertex(_vertex: VertexId) -> Option<Self> {
        None
    }

    fn from_edge(_edge: EdgeId) -> Option<Self> {
        None
    }
}

impl GraphElement for VertexId {
    fn conjugate<M: DataMaster>(graph: &GraphCore<M>, id: Self) -> Self {
        graph.conjugate_vertex(id)
    }

    fn from_vertex(vertex: VertexId) -> Option<Self> {
        Some(vertex)
    }
}

impl GraphElement for EdgeId {
    fn conjugate<M: DataMaster>(graph: &GraphCore<M>, id: Self) -> Self {
        graph.conjugate_edge(id)
    }

    fn from_edge(edge: EdgeId) -> Option<Self> {
        Some(edge)
    }
}

pub trait EraseKey<E> {
    fn erase(&mut self, element: &E) -> bool;
}

impl<E: Eq + Hash, S: BuildHasher> EraseKey<E> for HashSet<E, S> {
    fn erase(&mut self, element: &E) -> bool {
        self.remove(element)
    }
}

impl<E: Ord> EraseKey<E> for BTreeSet<E> {
    fn erase(&mut self, element: &E) -> bool {
        self.remove(element)
    }
}

impl<E: Eq + Hash, V, S: BuildHasher> EraseKey<E> for HashMap<E, V, S> {
    fn erase(&mut self, element: &E) -> bool {
        self.remove(element).is_some()
    }
}

impl<E: Ord, V> EraseKey<E> for BTreeMap<E, V> {
    fn erase(&mut self, element: &E) -> bool {
        self.remove(element).is_some()
    }
}

pub struct SmartWrapper<C, E> {
    container: Weak<Mutex<C>>,
    element: PhantomData<E>,
}

impl<C, E> SmartWrapper<C, E> {
    pub fn new(container: &Arc<Mutex<C>>) -> Self {
        Self {
            container: Arc::downgrade(container),
            element: PhantomData,
        }
    }

    pub fn reset(&mut self, container: &Arc<Mutex<C>>) {
        self.container = Arc::downgrade(container);
    }
}

impl<C: EraseKey<E>, E> SmartWrapper<C, E> {
    fn handle_delete(&mut self, element: Option<E>) {
        if let (Some(container), Some(element)) = (self.container.upgrade(), element) {
            container
                .lock()
                .expect("smart container lock is poisoned")
                .erase(&element);
        }
    }
}

impl<M: DataMaster, C: EraseKey<E>, E: GraphElement> ActionHandler<M> for SmartWrapper<C, E> {
    fn is_alive(&self) -> bool {
        self.container.strong_count() != 0
    }

    fn handle_delete_vertex(&mut self, _graph: &mut GraphCore<M>, vertex: VertexId) {
        self.handle_delete(E::from_vertex(vertex));
    }

    fn handle_delete_edge(&mut self, _graph: &mut GraphCore<M>, edge: EdgeId) {
        self.handle_delete(E::from_edge(edge));
    }
}

pub fn make_smart_wrapper<M, C, E>(
    graph: &mut ObservableGraph<M>,
    container: &Arc<Mutex<C>>,
) -> HandlerId
where
    M: DataMaster,
    C: EraseKey<E> + Send + 'static,
    E: GraphElement,
{
    graph.add_action_handler(GraphActionHandler::new(
        "SmartWrapper",
        SmartWrapper::<C, E>::new(container),
    ))
}

pub struct SmartContainer<C, E> {
    container: Arc<Mutex<C>>,
    handler_id: HandlerId,
    element: PhantomData<E>,
}

impl<C: EraseKey<E> + Send + 'static, E: GraphElement> SmartContainer<C, E> {
    pub fn new<M: DataMaster>(graph: &mut ObservableGraph<M>, container: C) -> Self {
        let container = Arc::new(Mutex::new(container));
        let handler_id = make_smart_wrapper::<M, C, E>(graph, &container);
        Self {
            container,
            handler_id,
            element: PhantomData,
        }
    }

    /// Release this guard before a graph mutation that could notify the handler.
    pub fn lock(&self) -> MutexGuard<'_, C> {
        self.container
            .lock()
            .expect("smart container lock is poisoned")
    }

    pub fn handler_id(&self) -> HandlerId {
        self.handler_id
    }
}

pub fn make_smart_container<M, C, E>(
    graph: &mut ObservableGraph<M>,
    container: C,
) -> SmartContainer<C, E>
where
    M: DataMaster,
    C: EraseKey<E> + Send + 'static,
    E: GraphElement,
{
    SmartContainer::new(graph, container)
}

pub trait EdgeSet: EraseKey<EdgeId> {
    fn insert_edge(&mut self, edge: EdgeId);
}

impl<S: BuildHasher> EdgeSet for HashSet<EdgeId, S> {
    fn insert_edge(&mut self, edge: EdgeId) {
        self.insert(edge);
    }
}

impl EdgeSet for BTreeSet<EdgeId> {
    fn insert_edge(&mut self, edge: EdgeId) {
        self.insert(edge);
    }
}

pub struct SmartEdgeSetWrapper<C> {
    container: Weak<Mutex<C>>,
}

impl<C: EdgeSet> SmartEdgeSetWrapper<C> {
    pub fn new(container: &Arc<Mutex<C>>) -> Self {
        Self {
            container: Arc::downgrade(container),
        }
    }

    fn with_container(&self, update: impl FnOnce(&mut C)) {
        if let Some(container) = self.container.upgrade() {
            update(&mut container.lock().expect("smart edge set lock is poisoned"));
        }
    }

    pub fn fill(&self, edges: impl IntoIterator<Item = EdgeId>) {
        self.with_container(|container| {
            for edge in edges {
                container.insert_edge(edge);
            }
        });
    }
}

impl<M: DataMaster, C: EdgeSet> ActionHandler<M> for SmartEdgeSetWrapper<C> {
    fn is_alive(&self) -> bool {
        self.container.strong_count() != 0
    }

    fn handle_delete_edge(&mut self, _graph: &mut GraphCore<M>, edge: EdgeId) {
        self.with_container(|container| {
            container.erase(&edge);
        });
    }

    fn handle_merge(&mut self, _graph: &mut GraphCore<M>, old: &[EdgeId], new: EdgeId) {
        self.with_container(|container| {
            let mut removed = false;
            for edge in old {
                removed |= container.erase(edge);
            }
            if removed {
                container.insert_edge(new);
            }
        });
    }

    fn handle_glue(
        &mut self,
        _graph: &mut GraphCore<M>,
        new: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        self.with_container(|container| {
            let first_removed = container.erase(&first);
            let second_removed = container.erase(&second);
            if first_removed || second_removed {
                container.insert_edge(new);
            }
        });
    }

    fn handle_split(
        &mut self,
        _graph: &mut GraphCore<M>,
        old: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        self.with_container(|container| {
            if container.erase(&old) {
                container.insert_edge(first);
                container.insert_edge(second);
            }
        });
    }
}

pub fn make_smart_edge_set_wrapper<M: DataMaster, C: EdgeSet + Send + 'static>(
    graph: &mut ObservableGraph<M>,
    container: &Arc<Mutex<C>>,
) -> HandlerId {
    graph.add_action_handler(GraphActionHandler::new(
        "SmartEdgeSetWrapper",
        SmartEdgeSetWrapper::new(container),
    ))
}

pub struct SmartEdgeSet<C = HashSet<EdgeId>> {
    container: Arc<Mutex<C>>,
    handler_id: HandlerId,
}

impl<C: EdgeSet + Send + 'static> SmartEdgeSet<C> {
    pub fn new<M: DataMaster>(graph: &mut ObservableGraph<M>, container: C) -> Self {
        let container = Arc::new(Mutex::new(container));
        let handler_id = make_smart_edge_set_wrapper(graph, &container);
        Self {
            container,
            handler_id,
        }
    }

    /// Release this guard before a graph mutation that could notify the handler.
    pub fn lock(&self) -> MutexGuard<'_, C> {
        self.container
            .lock()
            .expect("smart edge set lock is poisoned")
    }

    pub fn fill(&self, edges: impl IntoIterator<Item = EdgeId>) {
        SmartEdgeSetWrapper::new(&self.container).fill(edges);
    }

    pub fn handler_id(&self) -> HandlerId {
        self.handler_id
    }
}

pub fn make_smart_edge_set<M: DataMaster, C: EdgeSet + Send + 'static>(
    graph: &mut ObservableGraph<M>,
    container: C,
) -> SmartEdgeSet<C> {
    SmartEdgeSet::new(graph, container)
}

#[derive(Clone)]
struct PendingElement<E, P> {
    id: E,
    priority: Option<P>,
}

impl<E: PartialEq, P> PartialEq for PendingElement<E, P> {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

struct RankedQueue<E: GraphElement, P: Clone + Ord + Hash> {
    heap: ErasablePriorityQueueKeyDirtyHeap<(P, E)>,
    elements: HashMap<E, PendingElement<E, P>>,
}

impl<E: GraphElement, P: Clone + Ord + Hash> Default for RankedQueue<E, P> {
    fn default() -> Self {
        Self {
            heap: ErasablePriorityQueueKeyDirtyHeap::default(),
            elements: HashMap::new(),
        }
    }
}

impl<E: GraphElement, P: Clone + Ord + Hash> ErasableQueue<PendingElement<E, P>>
    for RankedQueue<E, P>
{
    fn pop(&mut self) -> Option<PendingElement<E, P>> {
        let (_, id) = self.heap.pop()?;
        self.elements.remove(&id)
    }

    fn top(&self) -> Option<&PendingElement<E, P>> {
        let (_, id) = self.heap.top()?;
        self.elements.get(id)
    }

    fn push(&mut self, element: PendingElement<E, P>) {
        let id = element.id;
        if let Some(previous) = self.elements.get(&id) {
            if previous.priority == element.priority {
                return;
            }
            self.heap.erase(&(
                previous
                    .priority
                    .clone()
                    .expect("scheduled element has a priority"),
                id,
            ));
        }
        let priority = element
            .priority
            .clone()
            .expect("scheduled element has a priority");
        self.heap.push((priority, id));
        self.elements.insert(id, element);
    }

    fn erase(&mut self, element: &PendingElement<E, P>) -> bool {
        let Some(previous) = self.elements.remove(&element.id) else {
            return false;
        };
        let priority = previous.priority.expect("scheduled element has a priority");
        self.heap.erase(&(priority, previous.id))
    }

    fn clear(&mut self) {
        self.heap.clear();
        self.elements.clear();
    }

    fn size(&self) -> usize {
        self.elements.len()
    }
}

type Priority<M, E, P> = dyn Fn(&GraphCore<M>, E) -> P + Send;
type Condition<M, E> = dyn Fn(&GraphCore<M>, E) -> bool + Send;

struct SmartState<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash> {
    inner: DynamicQueueIteratorBase<PendingElement<E, P>, RankedQueue<E, P>>,
    add_new: bool,
    canonical_only: bool,
    priority: Box<Priority<M, E, P>>,
    add_condition: Box<Condition<M, E>>,
}

impl<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash> SmartState<M, E, P> {
    fn push(&mut self, graph: &GraphCore<M>, id: E) {
        if (!self.canonical_only || id <= E::conjugate(graph, id))
            && (self.add_condition)(graph, id)
        {
            self.inner.push(PendingElement {
                id,
                priority: Some((self.priority)(graph, id)),
            });
        }
    }

    fn erase(&mut self, graph: &GraphCore<M>, id: E) {
        if !self.canonical_only || id <= E::conjugate(graph, id) {
            self.inner.erase(&PendingElement { id, priority: None });
        }
    }
}

struct SmartIteratorHandler<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash> {
    state: Weak<Mutex<SmartState<M, E, P>>>,
}

impl<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash> SmartIteratorHandler<M, E, P> {
    fn handle_add(&mut self, graph: &GraphCore<M>, id: Option<E>) {
        if let (Some(state), Some(id)) = (self.state.upgrade(), id) {
            let mut state = state.lock().expect("smart iterator lock is poisoned");
            if state.add_new {
                state.push(graph, id);
            }
        }
    }

    fn handle_delete(&mut self, graph: &GraphCore<M>, id: Option<E>) {
        if let (Some(state), Some(id)) = (self.state.upgrade(), id) {
            state
                .lock()
                .expect("smart iterator lock is poisoned")
                .erase(graph, id);
        }
    }
}

impl<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash> ActionHandler<M>
    for SmartIteratorHandler<M, E, P>
{
    fn is_alive(&self) -> bool {
        self.state.strong_count() != 0
    }

    fn handle_add_vertex(&mut self, graph: &mut GraphCore<M>, vertex: VertexId) {
        self.handle_add(graph, E::from_vertex(vertex));
    }

    fn handle_add_edge(&mut self, graph: &mut GraphCore<M>, edge: EdgeId) {
        self.handle_add(graph, E::from_edge(edge));
    }

    fn handle_delete_vertex(&mut self, graph: &mut GraphCore<M>, vertex: VertexId) {
        self.handle_delete(graph, E::from_vertex(vertex));
    }

    fn handle_delete_edge(&mut self, graph: &mut GraphCore<M>, edge: EdgeId) {
        self.handle_delete(graph, E::from_edge(edge));
    }
}

/// An event-aware traversal whose priority is computed when an ID is inserted.
pub struct SmartIterator<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash = ()> {
    state: Arc<Mutex<SmartState<M, E, P>>>,
    handler_id: HandlerId,
}

impl<M: DataMaster + 'static, E: GraphElement, P: Clone + Ord + Hash + Send + 'static>
    SmartIterator<M, E, P>
{
    pub fn new(
        graph: &mut ObservableGraph<M>,
        name: impl Into<String>,
        add_new: bool,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, E) -> P + Send + 'static,
        add_condition: impl Fn(&GraphCore<M>, E) -> bool + Send + 'static,
    ) -> Self {
        let state = Arc::new(Mutex::new(SmartState {
            inner: DynamicQueueIteratorBase::default(),
            add_new,
            canonical_only,
            priority: Box::new(priority),
            add_condition: Box::new(add_condition),
        }));
        let handler_id = graph.add_action_handler(GraphActionHandler::new(
            name,
            SmartIteratorHandler {
                state: Arc::downgrade(&state),
            },
        ));
        Self { state, handler_id }
    }

    fn lock(&self) -> MutexGuard<'_, SmartState<M, E, P>> {
        self.state.lock().expect("smart iterator lock is poisoned")
    }

    pub fn push(&self, graph: &GraphCore<M>, id: E) {
        self.lock().push(graph, id);
    }

    pub fn insert(&self, graph: &GraphCore<M>, ids: impl IntoIterator<Item = E>) {
        let mut state = self.lock();
        for id in ids {
            state.push(graph, id);
        }
    }

    pub fn erase(&self, graph: &GraphCore<M>, id: E) {
        self.lock().erase(graph, id);
    }

    pub fn clear(&self) {
        self.lock().inner.clear();
    }

    pub fn canonical_only(&self) -> bool {
        self.lock().canonical_only
    }

    pub fn is_end(&self) -> bool {
        self.lock().inner.is_end()
    }

    pub fn size(&self) -> usize {
        self.lock().inner.size()
    }

    pub fn current(&self) -> Option<E> {
        self.lock().inner.current().map(|element| element.id)
    }

    pub fn advance(&self) {
        self.lock().inner.advance();
    }

    pub fn release_current(&self) {
        self.lock().inner.release_current();
    }

    pub fn handler_id(&self) -> HandlerId {
        self.handler_id
    }

    pub fn is_attached(&self, graph: &ObservableGraph<M>) -> bool {
        graph
            .action_handler(self.handler_id)
            .is_some_and(GraphActionHandler::is_attached)
    }

    pub fn attach(&self, graph: &mut ObservableGraph<M>) {
        graph
            .action_handler_mut(self.handler_id)
            .expect("smart iterator is not registered with this graph")
            .attach();
    }

    pub fn detach(&self, graph: &mut ObservableGraph<M>) {
        graph
            .action_handler_mut(self.handler_id)
            .expect("smart iterator is not registered with this graph")
            .detach();
    }
}

pub struct SmartSetIterator<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash = ()>(
    SmartIterator<M, E, P>,
);

impl<M: DataMaster + 'static, E: GraphElement> SmartSetIterator<M, E> {
    pub fn new(graph: &mut ObservableGraph<M>, add_new: bool, canonical_only: bool) -> Self {
        Self::with_priority(graph, add_new, canonical_only, |_, _| (), |_, _| true)
    }
}

impl<M: DataMaster + 'static, E: GraphElement, P: Clone + Ord + Hash + Send + 'static>
    SmartSetIterator<M, E, P>
{
    pub fn with_priority(
        graph: &mut ObservableGraph<M>,
        add_new: bool,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, E) -> P + Send + 'static,
        add_condition: impl Fn(&GraphCore<M>, E) -> bool + Send + 'static,
    ) -> Self {
        Self(SmartIterator::new(
            graph,
            "SmartSet",
            add_new,
            canonical_only,
            priority,
            add_condition,
        ))
    }

    pub fn from_elements(
        graph: &mut ObservableGraph<M>,
        elements: impl IntoIterator<Item = E>,
        add_new: bool,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, E) -> P + Send + 'static,
        add_condition: impl Fn(&GraphCore<M>, E) -> bool + Send + 'static,
    ) -> Self {
        let iterator = Self::with_priority(graph, add_new, canonical_only, priority, add_condition);
        iterator.insert(graph, elements);
        iterator
    }
}

impl<M: DataMaster, E: GraphElement, P: Clone + Ord + Hash> Deref for SmartSetIterator<M, E, P> {
    type Target = SmartIterator<M, E, P>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

pub struct SmartVertexIterator<M: DataMaster, P: Clone + Ord + Hash = ()>(
    SmartIterator<M, VertexId, P>,
);

impl<M: DataMaster + 'static> SmartVertexIterator<M> {
    pub fn new(graph: &mut ObservableGraph<M>, canonical_only: bool) -> Self {
        Self::with_priority(graph, canonical_only, |_, _| ())
    }
}

impl<M: DataMaster + 'static, P: Clone + Ord + Hash + Send + 'static> SmartVertexIterator<M, P> {
    pub fn get_id() -> usize {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        NEXT.fetch_add(1, Ordering::Relaxed)
    }

    pub fn with_priority(
        graph: &mut ObservableGraph<M>,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, VertexId) -> P + Send + 'static,
    ) -> Self {
        let name = format!("SmartVertexIterator {}", Self::get_id());
        let iterator = SmartIterator::new(graph, name, true, canonical_only, priority, |_, _| true);
        iterator.insert(graph, graph.vertices());
        Self(iterator)
    }
}

impl<M: DataMaster, P: Clone + Ord + Hash> Deref for SmartVertexIterator<M, P> {
    type Target = SmartIterator<M, VertexId, P>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

/// Traverses outgoing adjacency lists in vertex order.
pub struct GraphEdgeIterator<'a, M: DataMaster, V> {
    graph: &'a GraphCore<M>,
    vertices: V,
    outgoing: Option<ConjugateIterator<'a, M>>,
    canonical_only: bool,
}

impl<'a, M: DataMaster, V: Iterator<Item = VertexId>> GraphEdgeIterator<'a, M, V> {
    pub fn new(graph: &'a GraphCore<M>, vertices: V, canonical_only: bool) -> Self {
        Self {
            graph,
            vertices,
            outgoing: None,
            canonical_only,
        }
    }

    fn canonical(&self, edge: EdgeId) -> bool {
        edge <= self.graph.conjugate_edge(edge)
    }

    fn skip(&mut self) -> Option<EdgeId> {
        loop {
            if let Some(edge) = self.outgoing.as_mut().and_then(Iterator::next) {
                if !self.canonical_only || self.canonical(edge) {
                    return Some(edge);
                }
            } else {
                self.outgoing = Some(self.graph.outgoing_edges(self.vertices.next()?));
            }
        }
    }
}

impl<M: DataMaster, V: Iterator<Item = VertexId>> Iterator for GraphEdgeIterator<'_, M, V> {
    type Item = EdgeId;

    fn next(&mut self) -> Option<Self::Item> {
        self.skip()
    }
}

impl<M: DataMaster, V: FusedIterator<Item = VertexId>> FusedIterator
    for GraphEdgeIterator<'_, M, V>
{
}

pub struct SmartEdgeIterator<M: DataMaster, P: Clone + Ord + Hash = ()>(
    SmartIterator<M, EdgeId, P>,
);

impl<M: DataMaster + 'static> SmartEdgeIterator<M> {
    pub fn new(graph: &mut ObservableGraph<M>, canonical_only: bool) -> Self {
        Self::with_priority(graph, canonical_only, |_, _| ())
    }
}

impl<M: DataMaster + 'static, P: Clone + Ord + Hash + Send + 'static> SmartEdgeIterator<M, P> {
    pub fn get_id() -> usize {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        NEXT.fetch_add(1, Ordering::Relaxed)
    }

    pub fn with_priority(
        graph: &mut ObservableGraph<M>,
        canonical_only: bool,
        priority: impl Fn(&GraphCore<M>, EdgeId) -> P + Send + 'static,
    ) -> Self {
        let name = format!("SmartEdgeIterator {}", Self::get_id());
        let iterator = SmartIterator::new(graph, name, true, canonical_only, priority, |_, _| true);
        iterator.insert(
            graph,
            GraphEdgeIterator::new(graph, graph.vertices(), false),
        );
        Self(iterator)
    }
}

impl<M: DataMaster, P: Clone + Ord + Hash> Deref for SmartEdgeIterator<M, P> {
    type Target = SmartIterator<M, EdgeId, P>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

pub struct IterationHelper<'a, M: DataMaster, E> {
    graph: &'a GraphCore<M>,
    element: PhantomData<E>,
}

impl<'a, M: DataMaster, E> IterationHelper<'a, M, E> {
    pub fn new(graph: &'a GraphCore<M>) -> Self {
        Self {
            graph,
            element: PhantomData,
        }
    }

    fn vertex_end(&self) -> VertexId {
        VertexId::new(self.graph.max_vid())
    }

    fn vertices_between(
        &self,
        start: Option<VertexId>,
        end: Option<VertexId>,
    ) -> impl Iterator<Item = VertexId> + 'a + use<'a, M, E> {
        let limit = end.unwrap_or_else(|| self.vertex_end());
        self.graph
            .vertices_from(start.unwrap_or_else(|| self.vertex_end()))
            .take_while(move |vertex| *vertex < limit)
    }
}

impl<'a, M: DataMaster> IterationHelper<'a, M, VertexId> {
    pub fn begin(&self) -> impl Iterator<Item = VertexId> + 'a + use<'a, M> {
        self.graph.vertices()
    }

    pub fn end(&self) -> Option<VertexId> {
        None
    }

    /// Returns vertex boundaries, with the first chunk receiving the remainder.
    pub fn chunks(&self, count: usize) -> Vec<Option<VertexId>> {
        assert!(count > 0);
        let size = self.graph.size();
        let chunk_size = size / count;
        let mut vertices = self.begin().peekable();
        let mut cuts = vec![vertices.peek().copied()];
        if count > 1 && chunk_size != 0 {
            let mut consumed = 0;
            for chunk in 1..count {
                let offset = size % count + chunk * chunk_size;
                vertices.nth(offset - consumed - 1);
                cuts.push(vertices.peek().copied());
                consumed = offset;
            }
        }
        cuts.push(self.end());
        cuts
    }

    pub fn ranges(&self, count: usize) -> Vec<impl Iterator<Item = VertexId> + 'a + use<'a, M>> {
        self.chunks(count)
            .windows(2)
            .map(|pair| self.vertices_between(pair[0], pair[1]))
            .collect()
    }
}

impl<'a, M: DataMaster> IterationHelper<'a, M, EdgeId> {
    pub fn begin(&self) -> impl Iterator<Item = EdgeId> + 'a + use<'a, M> {
        GraphEdgeIterator::new(self.graph, self.graph.vertices(), false)
    }

    pub fn end(&self) -> Option<VertexId> {
        None
    }

    /// Each edge boundary names the vertex containing its first outgoing edge.
    /// Consecutive boundaries can coincide when a vertex chunk has no edges.
    pub fn chunks(&self, count: usize) -> Vec<Option<VertexId>> {
        IterationHelper::<M, VertexId>::new(self.graph)
            .chunks(count)
            .into_iter()
            .map(|cut| {
                cut.and_then(|vertex| {
                    self.graph
                        .vertices_from(vertex)
                        .find(|&id| self.graph.outgoing_edge_count(id) != 0)
                })
            })
            .collect()
    }

    pub fn ranges(&self, count: usize) -> Vec<impl Iterator<Item = EdgeId> + 'a + use<'a, M>> {
        self.chunks(count)
            .windows(2)
            .map(|pair| {
                GraphEdgeIterator::new(self.graph, self.vertices_between(pair[0], pair[1]), false)
            })
            .collect()
    }
}
