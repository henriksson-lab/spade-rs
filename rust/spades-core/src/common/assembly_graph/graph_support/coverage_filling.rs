// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::thread;

use crate::common::kmer_index::ph_map::coverage_hash_map_builder::CoverageMap;
use crate::common::sequence::rtseq::RtSeq;

use super::super::core::coverage::CoverageIndex;
use super::super::core::debruijn_data::{CoverageData, DeBruijnDataMaster};
use super::super::core::graph::Graph;
use super::super::core::graph_core::{EdgeId, GraphCore, VertexId};
use super::super::core::graph_iterators::IterationHelper;
use super::detail_coverage::FlankingCoverage;

const EDGE_BATCH_SIZE: usize = 100_000;

type Core = GraphCore<DeBruijnDataMaster>;

/// Read-only packed k-mer coverage lookup.
///
/// The indexed count is independent of the key's orientation, corresponding
/// to the trivial inverter used by the upstream perfect hash map.
pub trait KmerCoverageLookup: Sync {
    fn get_coverage(&self, kmer: &RtSeq) -> u32;
}

struct EdgeCoverage {
    edge: EdgeId,
    raw: u32,
    flanking: u32,
}

struct EdgeChunk {
    next_vertex: Option<VertexId>,
    end_vertex: Option<VertexId>,
    skip_edges: usize,
}

impl EdgeChunk {
    fn new(start: Option<VertexId>, end: Option<VertexId>) -> Self {
        Self {
            next_vertex: start,
            end_vertex: end,
            skip_edges: 0,
        }
    }

    fn next_batch<T>(
        &mut self,
        graph: &Core,
        mut calculate: impl FnMut(EdgeId) -> Option<T>,
    ) -> Vec<T> {
        let Some(start) = self.next_vertex else {
            return Vec::new();
        };
        let mut updates = Vec::new();
        let mut scanned = 0;
        for vertex in graph
            .vertices_from(start)
            .take_while(|vertex| Some(*vertex) != self.end_vertex)
        {
            let skip = if vertex == start { self.skip_edges } else { 0 };
            for (offset, edge) in graph.outgoing_edges(vertex).enumerate().skip(skip) {
                updates.extend(calculate(edge));
                scanned += 1;
                if scanned == EDGE_BATCH_SIZE {
                    self.next_vertex = Some(vertex);
                    self.skip_edges = offset + 1;
                    return updates;
                }
            }
        }
        self.next_vertex = None;
        updates
    }
}

pub struct GraphCoverageFiller<'a, P: ?Sized> {
    graph: &'a mut Graph,
    phm: &'a P,
    flanking_coverage: &'a FlankingCoverage,
    coverage_index: CoverageIndex,
    k: usize,
    avg_range: usize,
}

impl<'a, P: KmerCoverageLookup + ?Sized> GraphCoverageFiller<'a, P> {
    pub fn new(
        graph: &'a mut Graph,
        k: usize,
        phm: &'a P,
        flanking_coverage: &'a FlankingCoverage,
        coverage_index: CoverageIndex,
    ) -> Self {
        assert!(k > 0 && k <= RtSeq::MAX_SIZE);
        Self {
            graph,
            phm,
            flanking_coverage,
            coverage_index,
            k,
            avg_range: flanking_coverage.averaging_range(),
        }
    }

    pub fn inc_coverage(&mut self, edge: EdgeId, offset: usize, value: u32) {
        let graph = self.graph.core_mut();
        self.coverage_index.inc_raw_coverage(graph, edge, value);
        if offset < self.avg_range {
            self.flanking_coverage.inc_raw_coverage(graph, edge, value);
        }
    }

    fn calculate_edge_coverage(
        graph: &Core,
        phm: &P,
        k: usize,
        avg_range: usize,
        edge: EdgeId,
    ) -> EdgeCoverage {
        let data = graph.edge_data(edge);
        let sequence = data.nucls();
        let mut raw = CoverageData::default();
        raw.set_coverage(data.raw_coverage());
        let mut flanking = CoverageData::default();
        flanking.set_coverage(data.flanking_coverage());
        let mut kmer: RtSeq = sequence.start_runtime(k);
        kmer.shift_right_this(b'A');
        for j in k - 1..sequence.size() {
            kmer.shift_left_this(sequence.get(j));
            let count = phm.get_coverage(&kmer) as i32;
            raw.inc_coverage(count);
            if j - (k - 1) < avg_range {
                flanking.inc_coverage(count);
            }
        }
        EdgeCoverage {
            edge,
            raw: raw.coverage(),
            flanking: flanking.coverage(),
        }
    }

    fn apply_coverage(&mut self, coverage: EdgeCoverage) {
        let graph = self.graph.core_mut();
        self.coverage_index
            .set_raw_coverage(graph, coverage.edge, coverage.raw);
        self.flanking_coverage
            .set_raw_coverage(graph, coverage.edge, coverage.flanking);
    }

    pub fn fill_coverage_from_edges(&mut self, edges: &mut impl Iterator<Item = EdgeId>) -> usize {
        let mut processed = 0;
        for edge in edges.take(EDGE_BATCH_SIZE) {
            let result =
                Self::calculate_edge_coverage(self.graph, self.phm, self.k, self.avg_range, edge);
            self.apply_coverage(result);
            processed += 1;
        }
        processed
    }

    pub fn fill(&mut self, nthreads: usize) -> usize {
        self.fill_batched(
            nthreads,
            |graph, phm, k, avg_range, edge| {
                Some(Self::calculate_edge_coverage(
                    graph, phm, k, avg_range, edge,
                ))
            },
            |filler, coverage| {
                filler.apply_coverage(coverage);
                1
            },
        )
    }

    fn fill_batched<T: Send>(
        &mut self,
        nthreads: usize,
        calculate: impl Fn(&Core, &P, usize, usize, EdgeId) -> Option<T> + Sync,
        mut apply: impl FnMut(&mut Self, T) -> usize,
    ) -> usize {
        assert!(nthreads > 0);
        let count = nthreads
            .checked_mul(10)
            .expect("coverage chunk count overflow");
        let cuts = IterationHelper::<_, EdgeId>::new(self.graph).chunks(count);
        let mut ranges: Vec<_> = cuts
            .windows(2)
            .map(|pair| EdgeChunk::new(pair[0], pair[1]))
            .collect();

        let mut processed = 0;
        while ranges.iter().any(|range| range.next_vertex.is_some()) {
            for group in ranges.chunks_mut(nthreads) {
                let graph: &Core = self.graph;
                let phm = self.phm;
                let k = self.k;
                let avg_range = self.avg_range;
                let calculate_batch = |range: &mut EdgeChunk| {
                    range.next_batch(graph, |edge| calculate(graph, phm, k, avg_range, edge))
                };
                let batches: Vec<_> = if group.len() == 1 {
                    vec![calculate_batch(&mut group[0])]
                } else {
                    thread::scope(|scope| {
                        let handles: Vec<_> = group
                            .iter_mut()
                            .filter(|range| range.next_vertex.is_some())
                            .map(|range| scope.spawn(move || calculate_batch(range)))
                            .collect();
                        handles
                            .into_iter()
                            .map(|handle| handle.join().expect("coverage worker panicked"))
                            .collect()
                    })
                };
                for batch in batches {
                    for coverage in batch {
                        processed += apply(self, coverage);
                    }
                }
            }
        }
        processed
    }
}

impl GraphCoverageFiller<'_, CoverageMap> {
    fn calculate_conjugate_coverage(
        graph: &Core,
        phm: &CoverageMap,
        k: usize,
        avg_range: usize,
        edge: EdgeId,
    ) -> Option<(EdgeCoverage, Option<EdgeCoverage>)> {
        let conjugate = graph.conjugate_edge(edge);
        if edge > conjugate {
            return None;
        }
        if edge == conjugate {
            return Some((
                Self::calculate_edge_coverage(graph, phm, k, avg_range, edge),
                None,
            ));
        }

        let data = graph.edge_data(edge);
        let reverse_data = graph.edge_data(conjugate);
        let sequence = data.nucls();
        let end_window = sequence.size().saturating_sub(avg_range);
        let mut sum = 0_u32;
        let mut start = 0_u32;
        let mut end = 0_u32;
        let mut kmer: RtSeq = sequence.start_runtime(k);
        kmer.shift_right_this(b'A');
        for j in k - 1..sequence.size() {
            kmer.shift_left_this(sequence.get(j));
            let count = phm.get_coverage(&kmer);
            if count > i32::MAX as u32 {
                // Keep the original accumulation order for signed coverage increments.
                return Some((
                    Self::calculate_edge_coverage(graph, phm, k, avg_range, edge),
                    Some(Self::calculate_edge_coverage(
                        graph, phm, k, avg_range, conjugate,
                    )),
                ));
            }
            sum = sum.wrapping_add(count);
            if j - (k - 1) < avg_range {
                start = start.wrapping_add(count);
            }
            if j >= end_window {
                end = end.wrapping_add(count);
            }
        }

        Some((
            EdgeCoverage {
                edge,
                raw: data.raw_coverage().wrapping_add(sum),
                flanking: data.flanking_coverage().wrapping_add(start),
            },
            Some(EdgeCoverage {
                edge: conjugate,
                raw: reverse_data.raw_coverage().wrapping_add(sum),
                flanking: reverse_data.flanking_coverage().wrapping_add(end),
            }),
        ))
    }
}

pub fn fill_coverage_and_flanking_from_phm<P: KmerCoverageLookup + ?Sized>(
    phm: &P,
    graph: &mut Graph,
    flanking_coverage: &FlankingCoverage,
    nthreads: usize,
) -> usize {
    let k = graph.k() as usize + 1;
    let coverage_index = graph.coverage_index();
    GraphCoverageFiller::new(graph, k, phm, flanking_coverage, coverage_index).fill(nthreads)
}

pub(crate) fn fill_conjugate_coverage_and_flanking_from_phm(
    phm: &CoverageMap,
    graph: &mut Graph,
    flanking_coverage: &FlankingCoverage,
    nthreads: usize,
) -> usize {
    let k = graph.k() as usize + 1;
    let coverage_index = graph.coverage_index();
    let mut filler = GraphCoverageFiller::new(graph, k, phm, flanking_coverage, coverage_index);
    filler.fill_batched(
        nthreads,
        GraphCoverageFiller::calculate_conjugate_coverage,
        |filler, (forward, reverse)| {
            filler.apply_coverage(forward);
            if let Some(reverse) = reverse {
                filler.apply_coverage(reverse);
                2
            } else {
                1
            }
        },
    )
}
