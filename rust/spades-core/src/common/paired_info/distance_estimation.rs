// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::sync::Mutex;
use std::thread;

use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::assembly_graph::core::graph_iterators::IterationHelper;
use crate::common::assembly_graph::paths::path_processor::{
    DistancesLengthsCallback, PathProcessor,
};
use crate::common::math::xmath::{eq, ge, le, ls};

use super::concurrent_pair_info_buffer::ConcurrentClusteredPairedInfoBuffer;
use super::histogram::HistogramWithWeight;
use super::index_point::{DeDistance, DeWeight, Point, RawPointTraits, rounded_d};
use super::pair_info_bounds::{
    pair_info_path_length_lower_bound, pair_info_path_length_upper_bound,
};
use super::pair_info_filters::AbstractPairInfoChecker;
use super::paired_info::{HistProxy, PairedInfoIndex, UnclusteredPairedInfoIndex};
use super::paired_info_buffer::{EdgePair, is_canonical};

pub type DistanceGraph = GraphCore<DeBruijnDataMaster>;
pub type GraphLengths = Vec<usize>;
pub type LengthMap = BTreeMap<EdgeId, GraphLengths>;
pub type EstimHist = Vec<(i32, f64)>;
pub type InHistogram<'a> = HistProxy<'a, RawPointTraits>;
pub type Buffer = ConcurrentClusteredPairedInfoBuffer;

pub struct GraphDistanceFinder<'g> {
    graph: &'g DistanceGraph,
    k: usize,
    insert_size: usize,
    gap: i32,
    delta: f64,
}

impl<'g> GraphDistanceFinder<'g> {
    pub fn new(graph: &'g Graph, insert_size: usize, read_length: usize, delta: usize) -> Self {
        Self {
            graph,
            k: graph.k() as usize,
            insert_size,
            gap: insert_size.wrapping_sub(2usize.wrapping_mul(read_length)) as i32,
            delta: delta as f64,
        }
    }

    pub fn get_graph_distances_lengths(&self, first: EdgeId, second: EdgeId) -> GraphLengths {
        let mut lengths = LengthMap::from([(second, Vec::new())]);
        self.fill_graph_distances_lengths(first, &mut lengths);
        lengths.remove(&second).expect("requested distance")
    }

    pub fn fill_graph_distances_lengths(&self, first: EdgeId, second_edges: &mut LengthMap) {
        if second_edges.is_empty() {
            return;
        }
        let first_length = self.graph.edge_length(first);
        let upper_bound = pair_info_path_length_upper_bound(self.k, self.insert_size, self.delta);
        let processor = PathProcessor::new(
            self.graph,
            self.graph.edge_end(first),
            upper_bound,
            PathProcessor::MAX_DIJKSTRA_VERTICES,
        );
        for (&second, distances) in second_edges {
            let lower_bound = pair_info_path_length_lower_bound(
                self.k,
                first_length,
                self.graph.edge_length(second),
                self.gap,
                self.delta,
            );
            let mut callback = DistancesLengthsCallback::new(self.graph);
            processor.process(
                self.graph.edge_start(second),
                lower_bound,
                upper_bound,
                &mut callback,
                usize::MAX,
            );
            *distances = callback.distances();
            for distance in &mut *distances {
                *distance = distance.wrapping_add(first_length);
            }
            if first == second {
                distances.push(0);
            }
            distances.sort_unstable();
        }
    }
}

pub trait AbstractDistanceEstimator {
    fn estimate(&self, result: &mut PairedInfoIndex, threads: usize);
    fn name(&self) -> &'static str;
    fn graph(&self) -> &DistanceGraph;
}

pub struct DistanceEstimator<'a> {
    graph: &'a DistanceGraph,
    index: &'a UnclusteredPairedInfoIndex,
    distance_finder: &'a GraphDistanceFinder<'a>,
    checker: &'a dyn AbstractPairInfoChecker,
    linkage_distance: usize,
    max_distance: DeDistance,
}

impl<'a> DistanceEstimator<'a> {
    pub fn new(
        graph: &'a DistanceGraph,
        index: &'a UnclusteredPairedInfoIndex,
        distance_finder: &'a GraphDistanceFinder<'a>,
        checker: &'a dyn AbstractPairInfoChecker,
        linkage_distance: usize,
        max_distance: usize,
    ) -> Self {
        Self {
            graph,
            index,
            distance_finder,
            checker,
            linkage_distance,
            max_distance: max_distance.into(),
        }
    }

    pub fn index(&self) -> &'a UnclusteredPairedInfoIndex {
        self.index
    }

    pub fn max_distance(&self) -> DeDistance {
        self.max_distance
    }

    pub fn fill_graph_distances_lengths(&self, first: EdgeId, second_edges: &mut LengthMap) {
        self.distance_finder
            .fill_graph_distances_lengths(first, second_edges);
    }

    pub fn cluster_result(&self, _pair: EdgePair, estimated: &EstimHist) -> HistogramWithWeight {
        let mut result = HistogramWithWeight::new();
        let mut i = 0;
        while i < estimated.len() {
            let left = i;
            let mut weight = DeWeight::from(estimated[i].1);
            while i + 1 < estimated.len()
                && estimated[i + 1].0.wrapping_sub(estimated[i].0) <= self.linkage_distance as i32
            {
                i += 1;
                weight += estimated[i].1;
            }
            let center =
                DeDistance::from(f64::from(estimated[left].0.wrapping_add(estimated[i].0)) * 0.5);
            let variance = (f64::from(estimated[i].0.wrapping_sub(estimated[left].0)) * 0.5) as f32;
            result.insert(Point::new(center, weight, variance));
            i += 1;
        }
        result
    }

    pub fn add_to_result(&self, clustered: &HistogramWithWeight, pair: EdgePair, result: &Buffer) {
        let filtered: HistogramWithWeight = clustered
            .iter()
            .copied()
            .filter(|&point| self.checker.check(pair.0, pair.1, point))
            .collect();
        result.add_many(self.graph, pair.0, pair.1, filtered.iter().copied());
    }

    pub(super) fn estimate_with(
        &self,
        result: &mut PairedInfoIndex,
        threads: usize,
        process_edge: impl Fn(EdgeId, &UnclusteredPairedInfoIndex, &Buffer) + Sync,
    ) {
        let buffer = Buffer::new();
        for_each_graph_edge(self.graph, threads, |edge| {
            process_edge(edge, self.index, &buffer);
        });
        result.merge(self.graph, &buffer.take());
    }

    pub fn estimate_edge_pair_distances(
        &self,
        pair: EdgePair,
        histogram: &InHistogram<'_>,
        raw_forward: &[usize],
    ) -> EstimHist {
        let (Some(minimum), Some(maximum)) = (histogram.min(), histogram.max()) else {
            return Vec::new();
        };
        let maximum_distance = f32::from(self.max_distance);
        let min_d = rounded_d(&minimum).wrapping_sub(maximum_distance as i32);
        let max_d = rounded_d(&maximum).wrapping_add(maximum_distance as i32);
        let forward: Vec<f32> = raw_forward
            .iter()
            .map(|&distance| distance as i32)
            .filter(|&distance| (min_d..=max_d).contains(&distance))
            .map(|distance| distance as f32)
            .collect();
        if forward.is_empty() {
            return Vec::new();
        }

        let first_length = self.graph.edge_length(pair.0) as f32;
        let second_length = self.graph.edge_length(pair.1) as f32;
        let mut current = 0;
        let mut weights = vec![0.0f32; forward.len()];
        for point in histogram.iter() {
            let distance = f32::from(point.d);
            let weight = f32::from(point.weight);
            if ls(2.0 * distance + second_length, first_length) {
                continue;
            }

            while current + 1 < forward.len() && forward[current + 1] < distance {
                current += 1;
            }
            if current + 1 < forward.len()
                && ls(forward[current + 1] - distance, distance - forward[current])
            {
                current += 1;
                if le((forward[current] - distance).abs(), maximum_distance) {
                    weights[current] += weight;
                }
            } else if current + 1 < forward.len()
                && eq(forward[current + 1] - distance, distance - forward[current])
            {
                if le((forward[current] - distance).abs(), maximum_distance) {
                    weights[current] += (f64::from(weight) * 0.5) as f32;
                }
                current += 1;
                if le((forward[current] - distance).abs(), maximum_distance) {
                    weights[current] += (f64::from(weight) * 0.5) as f32;
                }
            } else if le((forward[current] - distance).abs(), maximum_distance) {
                weights[current] += weight;
            }
        }

        let result: EstimHist = forward
            .iter()
            .zip(weights)
            .filter(|&(_, weight)| ge(weight, 0.0))
            .map(|(&distance, weight)| (distance as i32, f64::from(weight)))
            .collect();
        assert_eq!(
            result.len(),
            forward.len(),
            "negative paired distance weights"
        );
        result
    }

    pub(super) fn process_edge_with(
        &self,
        first: EdgeId,
        index: &UnclusteredPairedInfoIndex,
        result: &Buffer,
        estimates: impl Fn(EdgePair, &InHistogram<'_>, &[usize]) -> EstimHist,
    ) {
        let mut second_edges = index
            .get_half(self.graph, first)
            .iter()
            .map(|(edge, _)| (edge, Vec::new()))
            .collect();
        self.fill_graph_distances_lengths(first, &mut second_edges);

        for (second, forward) in second_edges {
            let pair = (first, second);
            assert!(is_canonical(self.graph, pair));
            let histogram = index.get(self.graph, first, second);
            let estimated = estimates(pair, &histogram, &forward);
            let clustered = self.cluster_result(pair, &estimated);
            self.add_to_result(&clustered, pair, result);
        }
    }

    pub fn process_edge(&self, edge: EdgeId, index: &UnclusteredPairedInfoIndex, result: &Buffer) {
        self.process_edge_with(edge, index, result, |pair, hist, forward| {
            self.estimate_edge_pair_distances(pair, hist, forward)
        });
    }
}

impl AbstractDistanceEstimator for DistanceEstimator<'_> {
    fn estimate(&self, result: &mut PairedInfoIndex, threads: usize) {
        self.estimate_with(result, threads, |edge, index, result| {
            self.process_edge(edge, index, result);
        });
    }

    fn name(&self) -> &'static str {
        "SIMPLE"
    }

    fn graph(&self) -> &DistanceGraph {
        self.graph
    }
}

pub(super) fn for_each_graph_edge(
    graph: &DistanceGraph,
    threads: usize,
    operation: impl Fn(EdgeId) + Sync,
) {
    let threads = threads.max(1);
    let edges = IterationHelper::<_, EdgeId>::new(graph);
    let ranges = edges.ranges(threads.saturating_mul(16));
    let workers = threads.min(ranges.len());
    let ranges = Mutex::new(ranges.into_iter());
    thread::scope(|scope| {
        for _ in 0..workers {
            let (ranges, operation) = (&ranges, &operation);
            scope.spawn(move || {
                loop {
                    let range = ranges.lock().expect("distance estimation ranges").next();
                    let Some(range) = range else { break };
                    for edge in range {
                        operation(edge);
                    }
                }
            });
        }
    });
}
