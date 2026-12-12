// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::iter::Peekable;
use std::thread;

use super::edge_info_updater::EdgeInfoUpdater;
use super::edge_position_index::{EdgeIdHolder, KmerFreeEdgeIndex, PositionGraph};
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::core::graph_iterators::IterationHelper;
use crate::common::assembly_graph::core::kmer_iterator::KmerIterator;
use crate::common::kmer_index::kmer_mph::boophf::Boophf;
use crate::common::kmer_index::kmer_mph::kmer_buckets::KmerSegmentPolicy;
use crate::common::kmer_index::kmer_mph::kmer_index::KmerIndex;
use crate::common::kmer_index::kmer_mph::kmer_index_builder::{KmerDiskCounter, KmerIndexBuilder};
use crate::common::kmer_index::kmer_mph::kmer_splitter::{KmerBufferLane, KmerSplitter, RawKmers};
use crate::common::kmer_index::kmer_mph::kmer_splitters::{
    KmerFilter, RtSeqKmerSplitter, fill_sequence,
};
use crate::common::kmer_index::ph_map::storing_traits::{InvertableStoring, StoringTypeFilter};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::seq_common::SeqElementType;
use crate::common::utils::filesystem::temporary::TmpDir;
use crate::common::utils::perf::serial_time_trace::scope;

pub struct DeBruijnGraphKmerSplitter<'a, F = StoringTypeFilter<InvertableStoring>> {
    sorting: RtSeqKmerSplitter,
    graph: &'a PositionGraph,
    filter: F,
    read_buffer_size: usize,
}

impl<'a, F: Default> DeBruijnGraphKmerSplitter<'a, F> {
    pub fn new(
        work_dir: TmpDir,
        k: usize,
        graph: &'a PositionGraph,
        read_buffer_size: usize,
    ) -> Self {
        Self {
            sorting: RtSeqKmerSplitter::new(work_dir, k),
            graph,
            filter: F::default(),
            read_buffer_size,
        }
    }
}

impl<F: KmerFilter + Sync> KmerSplitter<RtSeq> for DeBruijnGraphKmerSplitter<'_, F> {
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        let k = self.sorting.k();
        check_k(k)?;
        let out = self
            .sorting
            .prepare_buffers(num_files, nthreads, self.read_buffer_size)?;
        let graph = self.graph;
        let filter = &self.filter;
        let mut ranges: Vec<_> = IterationHelper::<_, EdgeId>::new(graph)
            .ranges(nthreads)
            .into_iter()
            .map(Iterator::peekable)
            .collect();

        while ranges.iter_mut().any(|range| range.peek().is_some()) {
            self.sorting.for_each_lane(&mut ranges, |lane, range| {
                Ok(fill_buffer_from_edges(graph, range, lane, k, filter))
            })?;
            self.sorting.dump_buffers(&out)?;
        }
        self.sorting.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.sorting.kmer_size()
    }

    fn k(&self) -> usize {
        self.sorting.k()
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<RtSeq> {
        self.sorting.bucket_policy()
    }
}

fn fill_buffer_from_edges(
    graph: &PositionGraph,
    range: &mut Peekable<impl Iterator<Item = EdgeId>>,
    lane: &mut KmerBufferLane<'_, RtSeq>,
    k: usize,
    filter: &impl KmerFilter,
) -> usize {
    let mut seqs = 0;
    while let Some(&edge) = range.peek() {
        let nucls = graph.edge_data(edge).nucls();
        seqs += 1;
        if fill_sequence(nucls, k, filter, |kmer| lane.push_sequence(kmer)) {
            // The upstream break skips the range iterator's increment.
            break;
        }
        range.next();
    }
    seqs
}

pub struct DeBruijnEdgeKmerSplitter<'a, F = StoringTypeFilter<InvertableStoring>> {
    sorting: RtSeqKmerSplitter,
    graph: &'a PositionGraph,
    edges: &'a [EdgeId],
    filter: F,
    read_buffer_size: usize,
}

impl<'a, F: Default> DeBruijnEdgeKmerSplitter<'a, F> {
    pub fn new(
        work_dir: TmpDir,
        k: usize,
        graph: &'a PositionGraph,
        edges: &'a [EdgeId],
        read_buffer_size: usize,
    ) -> Self {
        Self {
            sorting: RtSeqKmerSplitter::new(work_dir, k),
            graph,
            edges,
            filter: F::default(),
            read_buffer_size,
        }
    }
}

impl<F: KmerFilter + Sync> KmerSplitter<RtSeq> for DeBruijnEdgeKmerSplitter<'_, F> {
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        let k = self.sorting.k();
        check_k(k)?;
        let out = self
            .sorting
            .prepare_buffers(num_files, nthreads, self.read_buffer_size)?;
        let graph = self.graph;
        let filter = &self.filter;
        let edges = self.edges;
        let chunk_size = (edges.len() / nthreads.saturating_mul(10)).max(1);
        let mut ranges = vec![0..0; nthreads];
        ranges.extend(
            (0..edges.len())
                .step_by(chunk_size)
                .map(|from| from..(from + chunk_size).min(edges.len())),
        );

        while ranges.iter().any(|range| !range.is_empty()) {
            self.sorting.for_each_lane(&mut ranges, |lane, range| {
                let mut count = 0;
                for i in range {
                    let nucls = graph.edge_data(edges[i]).nucls();
                    count += 1;
                    if fill_sequence(nucls, k, filter, |kmer| lane.push_sequence(kmer)) {
                        break;
                    }
                }
                Ok(count)
            })?;
            self.sorting.dump_buffers(&out)?;
        }
        self.sorting.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.sorting.kmer_size()
    }

    fn k(&self) -> usize {
        self.sorting.k()
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<RtSeq> {
        self.sorting.bucket_policy()
    }
}

/// Packed input ranges for the direct graph-index build, in graph traversal
/// order. The exact BooPHF backend borrows these ranges until its build ends.
pub struct KmerGraphStorage {
    k: u32,
    buckets: Vec<Vec<SeqElementType>>,
    total_kmers: usize,
}

impl KmerGraphStorage {
    pub fn new(
        graph: &PositionGraph,
        k: u32,
        buckets: impl IntoIterator<Item = impl Iterator<Item = EdgeId>>,
    ) -> io::Result<Self> {
        check_k(k as usize)?;
        let width = RtSeq::get_data_size(k as usize);
        Self::from_packed(
            k,
            width,
            buckets
                .into_iter()
                .map(|bucket| Self::pack_bucket(graph, k, width, bucket))
                .collect::<io::Result<_>>()?,
        )
    }

    fn new_parallel<E: Iterator<Item = EdgeId> + Send>(
        graph: &PositionGraph,
        k: u32,
        mut buckets: Vec<E>,
        nthreads: usize,
    ) -> io::Result<Self> {
        if nthreads <= 1 || buckets.len() <= 1 {
            return Self::new(graph, k, buckets);
        }
        check_k(k as usize)?;
        let width = RtSeq::get_data_size(k as usize);
        let chunk_size = buckets.len().div_ceil(nthreads);
        let packed = thread::scope(|scope| {
            let workers: Vec<_> = buckets
                .chunks_mut(chunk_size)
                .map(|chunk| {
                    scope.spawn(move || {
                        chunk
                            .iter_mut()
                            .map(|bucket| Self::pack_bucket(graph, k, width, bucket))
                            .collect::<io::Result<Vec<_>>>()
                    })
                })
                .collect();
            let mut packed = Vec::new();
            for worker in workers {
                packed.extend(
                    worker
                        .join()
                        .expect("graph k-mer packing worker panicked")?,
                );
            }
            Ok::<_, io::Error>(packed)
        })?;
        Self::from_packed(k, width, packed)
    }

    fn pack_bucket(
        graph: &PositionGraph,
        k: u32,
        width: usize,
        edges: impl Iterator<Item = EdgeId>,
    ) -> io::Result<Vec<SeqElementType>> {
        let mut words = Vec::new();
        for edge in edges {
            let nucls = graph.edge_data(edge).nucls();
            for kmer in KmerIterator::from_sequence(nucls, k as usize).filter(RtSeq::is_minimal) {
                words.try_reserve(width).map_err(io::Error::other)?;
                words.extend_from_slice(&kmer.data()[..width]);
            }
        }
        Ok(words)
    }

    fn from_packed(k: u32, width: usize, buckets: Vec<Vec<SeqElementType>>) -> io::Result<Self> {
        let total_kmers = buckets.iter().try_fold(0_usize, |count, words| {
            count
                .checked_add(words.len() / width)
                .ok_or_else(|| io::Error::other("too many graph k-mers"))
        })?;
        Ok(Self {
            k,
            buckets,
            total_kmers,
        })
    }

    pub fn k(&self) -> u32 {
        self.k
    }

    pub fn total_kmers(&self) -> usize {
        self.total_kmers
    }

    pub fn bucket_size(&self, i: usize) -> usize {
        self.buckets[i].len() / RtSeq::get_data_size(self.k as usize)
    }

    pub fn bucket(&self, i: usize) -> &[SeqElementType] {
        &self.buckets[i]
    }

    pub fn num_buckets(&self) -> usize {
        self.buckets.len()
    }

    pub fn segment_policy(&self) -> KmerSegmentPolicy<RtSeq> {
        KmerSegmentPolicy::new(1)
    }
}

pub struct KmerFullGraphStorage(KmerGraphStorage);

impl KmerFullGraphStorage {
    pub fn new(graph: &PositionGraph, k: u32, num_buckets: usize) -> io::Result<Self> {
        Self::with_threads(graph, k, num_buckets, 1)
    }

    fn with_threads(
        graph: &PositionGraph,
        k: u32,
        num_buckets: usize,
        nthreads: usize,
    ) -> io::Result<Self> {
        let ranges = IterationHelper::<_, EdgeId>::new(graph).ranges(num_buckets.max(1));
        KmerGraphStorage::new_parallel(graph, k, ranges, nthreads).map(Self)
    }
}

pub struct KmerPartialGraphStorage(KmerGraphStorage);

impl KmerPartialGraphStorage {
    pub fn new(
        graph: &PositionGraph,
        k: u32,
        edges: &[EdgeId],
        num_buckets: usize,
    ) -> io::Result<Self> {
        Self::with_threads(graph, k, edges, num_buckets, 1)
    }

    fn with_threads(
        graph: &PositionGraph,
        k: u32,
        edges: &[EdgeId],
        num_buckets: usize,
        nthreads: usize,
    ) -> io::Result<Self> {
        if num_buckets <= 1 {
            return KmerGraphStorage::new(graph, k, [edges.iter().copied()]).map(Self);
        }
        let chunk_size = (edges.len() / num_buckets).max(1);
        let ranges = edges
            .chunks(chunk_size)
            .map(|edges| edges.iter().copied())
            .collect();
        KmerGraphStorage::new_parallel(graph, k, ranges, nthreads).map(Self)
    }
}

pub struct GraphPositionFillingIndexBuilder {
    nthreads: usize,
}

impl GraphPositionFillingIndexBuilder {
    pub fn new(nthreads: usize) -> Self {
        Self {
            nthreads: nthreads.max(1),
        }
    }

    pub fn build_index_from_graph<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
    ) -> io::Result<()> {
        let built = {
            let storage = {
                let _scope = scope("Edge index k-mer packing", "full");
                KmerFullGraphStorage::with_threads(
                    graph,
                    index.k(),
                    self.num_buckets(),
                    self.nthreads,
                )?
            };
            self.build_direct(&storage.0)?
        };
        index.install_index(built);
        let _scope = scope("Edge index position filling", "full");
        if self.nthreads == 1 {
            EdgeInfoUpdater.update_all(graph, index);
        } else {
            let ranges =
                IterationHelper::<_, EdgeId>::new(graph).ranges(self.nthreads.saturating_mul(16));
            index.fill_positions_parallel(graph, ranges, self.nthreads);
        }
        Ok(())
    }

    pub fn build_index_from_edges<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
        edges: &[EdgeId],
    ) -> io::Result<()> {
        let built = {
            let storage = {
                let _scope = scope("Edge index k-mer packing", "partial");
                KmerPartialGraphStorage::with_threads(
                    graph,
                    index.k(),
                    edges,
                    self.num_buckets(),
                    self.nthreads,
                )?
            };
            self.build_direct(&storage.0)?
        };
        index.install_index(built);
        let _scope = scope("Edge index position filling", "partial");
        if self.nthreads == 1 {
            EdgeInfoUpdater.update(graph, index, edges);
        } else {
            let chunk_size = edges
                .len()
                .div_ceil(self.nthreads.saturating_mul(16))
                .max(1);
            let ranges = edges
                .chunks(chunk_size)
                .map(|range| range.iter().copied())
                .collect();
            index.fill_positions_parallel(graph, ranges, self.nthreads);
        }
        Ok(())
    }

    pub fn build_index_from_graph_counted<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
        workdir: TmpDir,
        read_buffer_size: usize,
    ) -> io::Result<()> {
        let splitter: DeBruijnGraphKmerSplitter<'_> = DeBruijnGraphKmerSplitter::new(
            workdir.clone(),
            index.k() as usize,
            graph,
            read_buffer_size,
        );
        index.install_index(self.build_counted(workdir, splitter)?);
        EdgeInfoUpdater.update_all(graph, index);
        Ok(())
    }

    pub fn build_index_from_edges_counted<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
        edges: &[EdgeId],
        workdir: TmpDir,
        read_buffer_size: usize,
    ) -> io::Result<()> {
        let splitter: DeBruijnEdgeKmerSplitter<'_> = DeBruijnEdgeKmerSplitter::new(
            workdir.clone(),
            index.k() as usize,
            graph,
            edges,
            read_buffer_size,
        );
        index.install_index(self.build_counted(workdir, splitter)?);
        EdgeInfoUpdater.update(graph, index, edges);
        Ok(())
    }

    fn num_buckets(&self) -> usize {
        self.nthreads.saturating_mul(10)
    }

    fn build_direct(&self, storage: &KmerGraphStorage) -> io::Result<KmerIndex<RtSeq, Boophf>> {
        let _scope = scope("Edge index perfect hash construction", "");
        let width = RtSeq::get_data_size(storage.k() as usize);
        let threads = u32::try_from(self.nthreads).map_err(io::Error::other)?;
        let ranges: Vec<_> = (0..storage.num_buckets())
            .map(|i| storage.bucket(i))
            .collect();
        let backend = Boophf::build_ranges(&ranges, width, threads)?;
        let end = if storage.num_buckets() == 1 {
            storage.total_kmers()
        } else {
            0
        };
        KmerIndex::from_segments(vec![backend], vec![0, end])
    }

    fn build_counted(
        &self,
        workdir: TmpDir,
        splitter: impl KmerSplitter<RtSeq>,
    ) -> io::Result<KmerIndex<RtSeq, Boophf>> {
        let mut index = KmerIndex::new();
        let mut counter = KmerDiskCounter::new(workdir, splitter)?;
        KmerIndexBuilder::with_buckets(self.num_buckets(), self.nthreads)
            .build_index_from_counter(&mut index, &mut counter, false)?;
        Ok(index)
    }
}

fn check_k(k: usize) -> io::Result<()> {
    if k == 0 || k > RtSeq::MAX_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid edge index k-mer size",
        ));
    }
    Ok(())
}
