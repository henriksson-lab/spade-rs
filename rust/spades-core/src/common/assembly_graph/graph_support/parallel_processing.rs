// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::hash::Hash;
use std::marker::PhantomData;
use std::thread;

use super::basic_edge_conditions::EdgeCondition;
use super::edge_removal::{EdgeDisconnector, EdgeRemovalHandler, EdgeRemover};
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::core::graph_iterators::{
    GraphElement, IterationHelper, SmartSetIterator,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::utils::perf::serial_time_trace::scope;

pub trait ProcessingElement: GraphElement {
    fn iter(graph: &PositionGraph) -> impl Iterator<Item = Self> + '_;
    fn ranges(
        graph: &PositionGraph,
        chunk_count: usize,
    ) -> Vec<impl Iterator<Item = Self> + Send + '_>;
}

impl ProcessingElement for EdgeId {
    fn iter(graph: &PositionGraph) -> impl Iterator<Item = Self> + '_ {
        IterationHelper::<_, Self>::new(graph).begin()
    }

    fn ranges(
        graph: &PositionGraph,
        chunk_count: usize,
    ) -> Vec<impl Iterator<Item = Self> + Send + '_> {
        IterationHelper::<_, Self>::new(graph).ranges(chunk_count)
    }
}

impl ProcessingElement for VertexId {
    fn iter(graph: &PositionGraph) -> impl Iterator<Item = Self> + '_ {
        IterationHelper::<_, Self>::new(graph).begin()
    }

    fn ranges(
        graph: &PositionGraph,
        chunk_count: usize,
    ) -> Vec<impl Iterator<Item = Self> + Send + '_> {
        IterationHelper::<_, Self>::new(graph).ranges(chunk_count)
    }
}

pub trait InterestingElementFinder<E> {
    fn run(&self, graph: &PositionGraph, handler: &mut dyn FnMut(E)) -> bool;
}

pub struct TrivialInterestingElementFinder;

impl<E> InterestingElementFinder<E> for TrivialInterestingElementFinder {
    fn run(&self, _graph: &PositionGraph, _handler: &mut dyn FnMut(E)) -> bool {
        false
    }
}

pub struct SimpleInterestingElementFinder<E, C> {
    condition: C,
    element: PhantomData<E>,
}

impl<E, C> SimpleInterestingElementFinder<E, C> {
    pub fn new(condition: C) -> Self {
        Self {
            condition,
            element: PhantomData,
        }
    }
}

impl<E: ProcessingElement, C: Fn(&PositionGraph, E) -> bool> InterestingElementFinder<E>
    for SimpleInterestingElementFinder<E, C>
{
    fn run(&self, graph: &PositionGraph, handler: &mut dyn FnMut(E)) -> bool {
        for element in E::iter(graph).filter(|&element| (self.condition)(graph, element)) {
            handler(element);
        }
        false
    }
}

/// Keeps graph partitioning independent of the number of workers processing it.
#[derive(Clone, Copy)]
pub struct ParallelChunks {
    count: usize,
    thread_limit: usize,
}

impl ParallelChunks {
    pub fn new(count: usize, thread_limit: usize) -> Self {
        assert!(count > 0 && thread_limit > 0);
        Self {
            count,
            thread_limit,
        }
    }

    pub fn count(self) -> usize {
        self.count
    }

    pub(crate) fn workers_for(self, items: usize) -> usize {
        thread::available_parallelism()
            .map_or(1, usize::from)
            .min(self.thread_limit)
            .min(self.count)
            .min(items)
    }
}

impl From<usize> for ParallelChunks {
    fn from(count: usize) -> Self {
        Self::new(count, count)
    }
}

pub struct ParallelInterestingElementFinder<E, C> {
    condition: C,
    chunks: ParallelChunks,
    element: PhantomData<E>,
}

impl<E, C> ParallelInterestingElementFinder<E, C> {
    pub fn new(condition: C, chunks: impl Into<ParallelChunks>) -> Self {
        Self {
            condition,
            chunks: chunks.into(),
            element: PhantomData,
        }
    }
}

impl<E: ProcessingElement, C: Fn(&PositionGraph, E) -> bool + Sync>
    ParallelInterestingElementFinder<E, C>
{
    pub fn find_interesting_from_chunk_iterators(
        graph: &PositionGraph,
        ranges: Vec<impl Iterator<Item = E> + Send>,
        predicate: &C,
        handler: &mut dyn FnMut(E),
    ) {
        let chunks = ParallelChunks::from(ranges.len());
        Self::find_interesting_with_limit(graph, ranges, predicate, handler, chunks);
    }

    fn find_interesting_with_limit(
        graph: &PositionGraph,
        mut ranges: Vec<impl Iterator<Item = E> + Send>,
        predicate: &C,
        handler: &mut dyn FnMut(E),
        chunks: ParallelChunks,
    ) {
        assert!(!ranges.is_empty());
        let workers = chunks.workers_for(ranges.len());
        if workers == 1 {
            for element in ranges
                .into_iter()
                .flatten()
                .filter(|&e| predicate(graph, e))
            {
                handler(element);
            }
            return;
        }

        thread::scope(|scope| {
            let group_size = ranges.len().div_ceil(workers);
            let jobs: Vec<_> = ranges
                .chunks_mut(group_size)
                .map(|group| {
                    scope.spawn(move || {
                        group
                            .iter_mut()
                            .flatten()
                            .filter(|&e| predicate(graph, e))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            for job in jobs {
                for element in job.join().expect("graph candidate search panicked") {
                    handler(element);
                }
            }
        });
    }
}

impl<E: ProcessingElement, C: Fn(&PositionGraph, E) -> bool + Sync> InterestingElementFinder<E>
    for ParallelInterestingElementFinder<E, C>
{
    fn run(&self, graph: &PositionGraph, handler: &mut dyn FnMut(E)) -> bool {
        Self::find_interesting_with_limit(
            graph,
            E::ranges(graph, self.chunks.count()),
            &self.condition,
            handler,
            self.chunks,
        );
        false
    }
}

pub trait PersistentAlgorithmBase {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize;
}

pub type AlgoPtr<'a> = Box<dyn PersistentAlgorithmBase + 'a>;
pub type EdgeConditionT<'a> = dyn Fn(&PositionGraph, EdgeId) -> bool + Sync + 'a;

pub struct AlgorithmRunningHelper;

impl AlgorithmRunningHelper {
    pub fn run_algo(
        graph: &mut Graph,
        algorithm: &mut dyn PersistentAlgorithmBase,
        comment: &str,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let _trace = scope(comment, "");
        algorithm.run(graph, force_primary_launch, iter_run_progress)
    }

    pub fn run_optional_algo(
        graph: &mut Graph,
        algorithm: Option<&mut dyn PersistentAlgorithmBase>,
        comment: &str,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        algorithm.map_or(0, |algorithm| {
            Self::run_algo(
                graph,
                algorithm,
                comment,
                force_primary_launch,
                iter_run_progress,
            )
        })
    }

    pub fn iterative_thresholds_run(
        graph: &mut Graph,
        algorithm: &mut dyn PersistentAlgorithmBase,
        iteration_count: usize,
        all_primary: bool,
        first_primary: bool,
    ) -> usize {
        let mut triggered = 0;
        for i in 0..iteration_count {
            triggered += algorithm.run(
                graph,
                all_primary || (i == 0 && first_primary),
                (i + 1) as f64 / iteration_count as f64,
            );
        }
        triggered
    }

    pub fn looped_run(
        graph: &mut Graph,
        algorithm: &mut dyn PersistentAlgorithmBase,
        min_iteration_count: usize,
        max_iteration_count: usize,
        all_primary: bool,
        first_primary: bool,
        iter_run_progress: f64,
    ) -> usize {
        let mut triggered = 0;
        let mut changed = true;
        for i in 0..max_iteration_count {
            if !changed && i >= min_iteration_count {
                break;
            }
            let primary = all_primary || (first_primary && i == 0);
            let count = algorithm.run(graph, primary, iter_run_progress);
            changed = count > 0;
            triggered += count;
        }
        triggered
    }

    pub fn looped_run_primary_opening(
        graph: &mut Graph,
        algorithm: &mut dyn PersistentAlgorithmBase,
        primary_count: usize,
        max_iteration_count: usize,
        iter_run_progress: f64,
    ) -> usize {
        assert!(primary_count > 0 && max_iteration_count >= primary_count);
        let mut triggered = 0;
        if primary_count > 1 {
            triggered += Self::looped_run(
                graph,
                algorithm,
                primary_count - 1,
                primary_count - 1,
                true,
                true,
                iter_run_progress,
            );
        }
        triggered
            + Self::looped_run(
                graph,
                algorithm,
                1,
                max_iteration_count - primary_count + 1,
                false,
                true,
                iter_run_progress,
            )
    }
}

pub struct AdapterAlgorithm<F> {
    function: F,
}

impl<F> AdapterAlgorithm<F> {
    pub fn new(function: F) -> Self {
        Self { function }
    }
}

impl<F: FnMut(&mut Graph) -> usize> PersistentAlgorithmBase for AdapterAlgorithm<F> {
    fn run(
        &mut self,
        graph: &mut Graph,
        _force_primary_launch: bool,
        _iter_run_progress: f64,
    ) -> usize {
        (self.function)(graph)
    }
}

pub struct CompositeAlgorithm<'a> {
    algorithms: Vec<(AlgoPtr<'a>, String)>,
    launch_callback: Option<Box<dyn FnMut(&mut Graph) + 'a>>,
}

impl<'a> CompositeAlgorithm<'a> {
    pub fn new(launch_callback: Option<Box<dyn FnMut(&mut Graph) + 'a>>) -> Self {
        Self {
            algorithms: Vec::new(),
            launch_callback,
        }
    }

    pub fn add_algo(&mut self, algorithm: Option<AlgoPtr<'a>>, description: impl Into<String>) {
        if let Some(algorithm) = algorithm {
            self.algorithms.push((algorithm, description.into()));
        }
    }
}

impl PersistentAlgorithmBase for CompositeAlgorithm<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        if let Some(callback) = &mut self.launch_callback {
            callback(graph);
        }
        self.algorithms
            .iter_mut()
            .map(|(algorithm, description)| {
                AlgorithmRunningHelper::run_algo(
                    graph,
                    algorithm.as_mut(),
                    description,
                    force_primary_launch,
                    iter_run_progress,
                )
            })
            .sum()
    }
}

pub struct LoopedAlgorithm<'a> {
    algorithm: AlgoPtr<'a>,
    min_iteration_count: usize,
    max_iteration_count: usize,
    force_primary_for_all: bool,
}

impl<'a> LoopedAlgorithm<'a> {
    pub fn new(
        algorithm: AlgoPtr<'a>,
        min_iteration_count: usize,
        max_iteration_count: usize,
        force_primary_for_all: bool,
    ) -> Self {
        assert!(min_iteration_count > 0);
        Self {
            algorithm,
            min_iteration_count,
            max_iteration_count,
            force_primary_for_all,
        }
    }
}

impl PersistentAlgorithmBase for LoopedAlgorithm<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        AlgorithmRunningHelper::looped_run(
            graph,
            self.algorithm.as_mut(),
            self.min_iteration_count,
            self.max_iteration_count,
            force_primary_launch && self.force_primary_for_all,
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub trait ProcessingHooks<E> {
    fn prepare_iteration(&mut self, _graph: &PositionGraph, _progress: f64) {}

    fn proceed(&self, _graph: &PositionGraph, _element: E) -> bool {
        true
    }

    fn process(
        &mut self,
        graph: &mut Graph,
        element: E,
        return_for_consideration: &mut dyn FnMut(&PositionGraph, E),
    ) -> bool;
}

impl<E, F: FnMut(&mut Graph, E) -> bool> ProcessingHooks<E> for F {
    fn process(
        &mut self,
        graph: &mut Graph,
        element: E,
        _return_for_consideration: &mut dyn FnMut(&PositionGraph, E),
    ) -> bool {
        self(graph, element)
    }
}

/// Tracks candidate additions and deletions between runs on its construction graph.
pub struct PersistentProcessingAlgorithm<E: GraphElement, P: Clone + Ord + Hash = ()> {
    iterator: SmartSetIterator<DeBruijnDataMaster, E, P>,
    tracking: bool,
}

impl<E: GraphElement, P: Clone + Ord + Hash + Send + 'static> PersistentProcessingAlgorithm<E, P> {
    pub fn new(
        graph: &mut Graph,
        canonical_only: bool,
        priority: impl Fn(&PositionGraph, E) -> P + Send + 'static,
        track_changes: bool,
    ) -> Self {
        let iterator =
            SmartSetIterator::with_priority(graph, true, canonical_only, priority, |_, _| true);
        iterator.detach(graph);
        Self {
            iterator,
            tracking: track_changes,
        }
    }

    pub fn return_for_consideration(&self, graph: &PositionGraph, element: E) {
        self.iterator.push(graph, element);
    }

    pub fn run(
        &self,
        graph: &mut Graph,
        finder: &dyn InterestingElementFinder<E>,
        hooks: &mut impl ProcessingHooks<E>,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let mut primary_launch = force_primary_launch;
        if !self.iterator.is_attached(graph) {
            self.iterator.attach(graph);
            primary_launch = true;
        }

        if primary_launch {
            self.iterator.clear();
            finder.run(graph, &mut |element| {
                self.return_for_consideration(graph, element)
            });
        } else {
            assert!(self.tracking);
        }

        hooks.prepare_iteration(graph, iter_run_progress);
        let mut triggered = 0;
        while let Some(element) = self.iterator.current() {
            if !hooks.proceed(graph, element) {
                self.iterator.release_current();
                break;
            }
            if hooks.process(graph, element, &mut |graph, element| {
                self.return_for_consideration(graph, element);
            }) {
                triggered += 1;
            }
            self.iterator.advance();
        }

        if !self.tracking {
            self.iterator.detach(graph);
        }
        triggered
    }

    pub fn unregister(self, graph: &mut Graph) {
        graph.remove_action_handler(self.iterator.handler_id());
    }
}

type KeepCondition<'a> = dyn FnMut(&PositionGraph, EdgeId) -> bool + 'a;

pub struct ParallelEdgeRemovingAlgorithm<'a, C, P: Clone + Ord + Hash = ()> {
    base: PersistentProcessingAlgorithm<EdgeId, P>,
    remove_condition: C,
    chunks: ParallelChunks,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    keep_condition: Option<Box<KeepCondition<'a>>>,
}

impl<'a, C: EdgeCondition + Sync, P: Clone + Ord + Hash + Send + 'static>
    ParallelEdgeRemovingAlgorithm<'a, C, P>
{
    pub fn new(
        graph: &mut Graph,
        remove_condition: C,
        chunks: impl Into<ParallelChunks>,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
        canonical_only: bool,
        priority: impl Fn(&PositionGraph, EdgeId) -> P + Send + 'static,
        track_changes: bool,
        keep_condition: Option<Box<KeepCondition<'a>>>,
    ) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(
                graph,
                canonical_only,
                priority,
                track_changes,
            ),
            remove_condition,
            chunks,
            removal_handler,
            keep_condition,
        }
    }
}

impl<C: EdgeCondition + Sync, P: Clone + Ord + Hash + Send + 'static> PersistentAlgorithmBase
    for ParallelEdgeRemovingAlgorithm<'_, C, P>
{
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let condition = &self.remove_condition;
        let finder = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, edge| condition.check(graph, edge),
            self.chunks,
        );
        let keep_condition = &mut self.keep_condition;
        let removal_handler = &mut self.removal_handler;
        self.base.run(
            graph,
            &finder,
            &mut |graph: &mut Graph, edge| {
                if keep_condition
                    .as_deref_mut()
                    .is_some_and(|keep| keep(graph, edge))
                {
                    return false;
                }
                if condition.check(graph, edge) {
                    EdgeRemover::new(graph, removal_handler.as_deref_mut()).delete_edge(edge);
                    return true;
                }
                false
            },
            force_primary_launch,
            iter_run_progress,
        )
    }
}

pub struct DisconnectionAlgorithm<'a, C, P: Clone + Ord + Hash = ()> {
    base: PersistentProcessingAlgorithm<EdgeId, P>,
    condition: C,
    chunks: ParallelChunks,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
}

impl<'a, C: EdgeCondition + Sync, P: Clone + Ord + Hash + Send + 'static>
    DisconnectionAlgorithm<'a, C, P>
{
    pub fn new(
        graph: &mut Graph,
        condition: C,
        chunks: impl Into<ParallelChunks>,
        removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
        priority: impl Fn(&PositionGraph, EdgeId) -> P + Send + 'static,
        track_changes: bool,
    ) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(graph, false, priority, track_changes),
            condition,
            chunks,
            removal_handler,
        }
    }
}

impl<C: EdgeCondition + Sync, P: Clone + Ord + Hash + Send + 'static> PersistentAlgorithmBase
    for DisconnectionAlgorithm<'_, C, P>
{
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let condition = &self.condition;
        let finder = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, edge| condition.check(graph, edge),
            self.chunks,
        );
        let removal_handler = &mut self.removal_handler;
        self.base.run(
            graph,
            &finder,
            &mut |graph: &mut Graph, edge| {
                if condition.check(graph, edge) {
                    EdgeDisconnector::new(graph, removal_handler.as_deref_mut(), 1)
                        .disconnect(edge, true);
                    return true;
                }
                false
            },
            force_primary_launch,
            iter_run_progress,
        )
    }
}
