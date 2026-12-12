// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::io;
use std::thread;

use crate::common::assembly_graph::core::{
    construction_helper::ConstructionHelper,
    debruijn_data::{DeBruijnDataMaster, DeBruijnEdgeData, DeBruijnVertexData},
    graph::{EdgeId, Graph, VertexId},
};
use crate::common::io::kmers::kmer_iterator::RawKmerIterator;
use crate::common::kmer_index::{
    extension_index::{
        inout_mask::InOutMask,
        kmer_extension_index::{DeBruijnExtensionIndex, DeEdge, KeyWithHash},
    },
    kmer_mph::kmer_index::MphfBackend,
};
use crate::common::sequence::{
    rtseq::RtSeq,
    sequence::{Sequence, SequenceBuilder},
};
use crate::common::utils::perf::serial_time_trace::scope;

/// The older constructor takes an index that tracks the graph edge assigned to
/// each input k-mer, in addition to the available continuations.
pub trait GraphConstructionIndex {
    fn kmers(&self) -> impl Iterator<Item = RtSeq>;
    fn existing_edge(&self, key: &RtSeq) -> Option<EdgeId>;
    fn rival_edge_count(&self, key: &RtSeq) -> usize;
    fn next_edge_count(&self, key: &RtSeq) -> usize;
    fn next_edge(&self, key: &RtSeq) -> RtSeq;
}

pub struct DeBruijnGraphConstructor<'a, I> {
    graph: &'a mut Graph,
    origin: &'a I,
    kmer_size: usize,
}

impl<'a, I: GraphConstructionIndex> DeBruijnGraphConstructor<'a, I> {
    pub fn new(graph: &'a mut Graph, origin: &'a I) -> Self {
        let kmer_size = graph.k() as usize;
        Self {
            graph,
            origin,
            kmer_size,
        }
    }

    fn step_right_if_possible(&self, key: &mut RtSeq) -> bool {
        if self.origin.rival_edge_count(key) == 1 && self.origin.next_edge_count(key) == 1 {
            *key = self.origin.next_edge(key);
            return true;
        }
        false
    }

    fn go_right(&self, mut key: RtSeq) -> RtSeq {
        let initial = key;
        while self.step_right_if_possible(&mut key) && key != initial {}
        key
    }

    fn go_left(&self, key: RtSeq) -> RtSeq {
        !self.go_right(!key)
    }

    fn construct_seq_going_right(&self, mut key: RtSeq) -> Sequence {
        let mut builder = SequenceBuilder::default();
        builder.append(&key);
        let initial = key;
        while self.step_right_if_possible(&mut key) && key != initial {
            builder.append_nucl(key.get(self.kmer_size));
        }
        builder.build_sequence()
    }

    fn construct_sequence_with_edge(&self, key: RtSeq) -> Sequence {
        self.construct_seq_going_right(self.go_left(key))
    }

    fn find_vertex_by_outgoing_edges(&self, kmer: RtSeq) -> Option<VertexId> {
        (0..4)
            .find_map(|nucl| self.origin.existing_edge(&kmer.push_back(nucl)))
            .map(|edge| self.graph.edge_start(edge))
    }

    fn find_vertex_by_incoming_edges(&self, kmer: RtSeq) -> Option<VertexId> {
        (0..4)
            .find_map(|nucl| self.origin.existing_edge(&kmer.push_front(nucl)))
            .map(|edge| self.graph.edge_end(edge))
    }

    fn find_vertex(&self, kmer: RtSeq) -> Option<VertexId> {
        self.find_vertex_by_outgoing_edges(kmer)
            .or_else(|| self.find_vertex_by_incoming_edges(kmer))
    }

    fn find_vertex_maybe_missing(&mut self, kmer: RtSeq) -> VertexId {
        self.find_vertex(kmer)
            .unwrap_or_else(|| self.graph.add_vertex_overlap(u32::MAX))
    }

    fn find_end_maybe_missing(
        &mut self,
        start: VertexId,
        start_kmer: RtSeq,
        end_kmer: RtSeq,
    ) -> VertexId {
        if start_kmer == end_kmer {
            start
        } else if start_kmer == !end_kmer {
            self.graph.conjugate_vertex(start)
        } else {
            self.find_vertex_maybe_missing(end_kmer)
        }
    }

    fn construct_part(&mut self, keys: &[RtSeq], sequences: &[Sequence]) {
        for (key, sequence) in keys.iter().zip(sequences) {
            if self.origin.existing_edge(key).is_some() {
                continue;
            }
            let start_key = RtSeq::from_sequence(self.kmer_size, sequence, 0);
            let end_key =
                RtSeq::from_sequence(self.kmer_size, sequence, sequence.size() - self.kmer_size);
            let start = self.find_vertex_maybe_missing(start_key);
            let end = self.find_end_maybe_missing(start, start_key, end_key);
            self.graph.add_sequence_edge(start, end, sequence);
        }
    }

    fn add_kmers(
        &self,
        kmers: &mut impl Iterator<Item = RtSeq>,
        queue_size: usize,
        keys: &mut Vec<RtSeq>,
    ) {
        while keys.len() < queue_size {
            let Some(key) = kmers.next() else {
                break;
            };
            if self.origin.existing_edge(&key).is_none() {
                keys.push(key);
            }
        }
    }

    fn calculate_sequences(&self, keys: &[RtSeq], sequences: &mut Vec<Sequence>) {
        sequences.clear();
        sequences.extend(
            keys.iter()
                .map(|&key| self.construct_sequence_with_edge(key)),
        );
    }

    pub fn construct_graph(
        &mut self,
        queue_min_size: usize,
        queue_max_size: usize,
        queue_growth_rate: f64,
    ) {
        assert!(queue_min_size > 0 && queue_max_size >= queue_min_size);
        let mut kmers = self.origin.kmers().peekable();
        let mut queue_size = queue_min_size;
        let mut keys = Vec::with_capacity(queue_size);
        let mut sequences = Vec::with_capacity(queue_max_size);
        while kmers.peek().is_some() {
            self.add_kmers(&mut kmers, queue_size, &mut keys);
            self.calculate_sequences(&keys, &mut sequences);
            self.construct_part(&keys, &sequences);
            keys.clear();
            queue_size =
                ((queue_size as f64 * queue_growth_rate) as usize).clamp(1, queue_max_size);
        }
    }
}

pub struct UnbranchingPathExtractor<'a, M> {
    origin: &'a DeBruijnExtensionIndex<M>,
    kmer_size: usize,
}

impl<'a, M: MphfBackend> UnbranchingPathExtractor<'a, M> {
    pub fn new(origin: &'a DeBruijnExtensionIndex<M>, k: usize) -> Self {
        Self {
            origin,
            kmer_size: k,
        }
    }

    fn is_junction(&self, key: &KeyWithHash<'_, M>) -> bool {
        Self::is_junction_mask(&self.origin.get_value(key))
    }

    fn is_junction_mask(mask: &InOutMask) -> bool {
        !mask.check_unique_outgoing() || !mask.check_unique_incoming()
    }

    fn add_start_de_edges_for_vertex<'k>(
        &self,
        key: &KeyWithHash<'k, M>,
        mask: InOutMask,
        edges: &mut Vec<DeEdge<'k, M>>,
    ) {
        for nucl in 0..4 {
            if mask.check_outgoing(nucl) {
                edges.push(DeEdge::new(
                    key.clone(),
                    self.origin.get_outgoing(key, nucl),
                ));
            }
        }
    }

    fn add_start_de_edges<'k>(&self, key: KeyWithHash<'k, M>, edges: &mut Vec<DeEdge<'k, M>>) {
        edges.clear();
        let extensions = self.origin.get_value(&key);
        if !Self::is_junction_mask(&extensions) {
            return;
        }
        self.add_start_de_edges_for_vertex(&key, extensions, edges);
        let reverse = !key;
        if !reverse.is_minimal() {
            self.add_start_de_edges_for_vertex(&reverse, self.origin.get_value(&reverse), edges);
        }
    }

    fn step_right_if_possible(&self, key: &mut KeyWithHash<'_, M>) -> bool {
        let mask = self.origin.get_value(key);
        if mask.check_unique_outgoing() && mask.check_unique_incoming() {
            *key = self.origin.get_outgoing(key, mask.get_unique_outgoing());
            return true;
        }
        false
    }

    fn step_edge_right_if_possible(&self, edge: &mut DeEdge<'_, M>) -> bool {
        let mask = self.origin.get_value(&edge.end);
        if mask.check_unique_outgoing() && mask.check_unique_incoming() {
            *edge = DeEdge::new(
                edge.end.clone(),
                self.origin
                    .get_outgoing(&edge.end, mask.get_unique_outgoing()),
            );
            return true;
        }
        false
    }

    fn min_by_key<'k>(first: KeyWithHash<'k, M>, second: KeyWithHash<'k, M>) -> KeyWithHash<'k, M> {
        if first.key().less(second.key()) {
            first
        } else {
            second
        }
    }

    fn find_minimal_kmer_in_loop<'k>(
        &self,
        start: &KeyWithHash<'k, M>,
    ) -> io::Result<KeyWithHash<'k, M>> {
        let mut minimal = Self::min_by_key(start.clone(), !start.clone());
        let mut key = start.clone();
        loop {
            if !self.step_right_if_possible(&mut key) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "perfect loop reaches a junction",
                ));
            }
            if key == *start {
                return Ok(minimal);
            }
            minimal = Self::min_by_key(minimal, key.clone());
            minimal = Self::min_by_key(minimal, !key.clone());
        }
    }

    fn construct_sequence_with_edge(
        &self,
        mut edge: DeEdge<'_, M>,
        builder: &mut SequenceBuilder,
    ) -> Sequence {
        builder.clear();
        builder.append(edge.start.key());
        builder.append_nucl(edge.end.get(self.kmer_size - 1));
        let initial = DeEdge::new(edge.start.clone(), edge.end.clone());
        while self.step_edge_right_if_possible(&mut edge) && edge != initial {
            builder.append_nucl(edge.end.get(self.kmer_size - 1));
        }
        builder.build_sequence()
    }

    fn split_loop(&self, seq: &Sequence, pos: usize) -> Vec<Sequence> {
        let first = seq.subseq(pos, pos + self.kmer_size + 1);
        let tail = seq.subseq(pos + 1, seq.size() - self.kmer_size);
        let head = seq.subseq(0, pos + self.kmer_size);
        vec![first, &tail + &head]
    }

    fn construct_loop_from_vertex(
        &self,
        key: &KeyWithHash<'_, M>,
        builder: &mut SequenceBuilder,
    ) -> Vec<Sequence> {
        let edge = DeEdge::new(key.clone(), self.origin.get_unique_outgoing(key));
        let sequence = self.construct_sequence_with_edge(edge, builder);
        let mut kmer = RtSeq::from_sequence(self.kmer_size + 1, &sequence, 0) >> b'A';
        for i in self.kmer_size..sequence.size() {
            kmer <<= sequence.get(i);
            if kmer == !kmer {
                return self.split_loop(&sequence, i - self.kmer_size);
            }
        }
        vec![sequence]
    }

    fn calculate_sequences(
        &self,
        reader: &mut RawKmerIterator<RtSeq>,
        sequences: &mut Vec<Sequence>,
    ) -> io::Result<()> {
        let mut builder = SequenceBuilder::default();
        let mut start_edges = Vec::with_capacity(8);
        while let Some(words) = reader.next_record()? {
            let key = self
                .origin
                .construct_kwh(RtSeq::from_const_data(self.kmer_size, words));
            self.add_start_de_edges(key, &mut start_edges);
            for edge in start_edges.drain(..) {
                let sequence = self.construct_sequence_with_edge(edge, &mut builder);
                if sequence >= sequence.reverse_complement() {
                    sequences.push(sequence);
                }
            }
        }
        Ok(())
    }

    pub fn extract_unbranching_paths_from_readers(
        &self,
        readers: &mut [RawKmerIterator<RtSeq>],
    ) -> io::Result<Vec<Sequence>> {
        let mut sequences = Vec::new();
        for reader in readers {
            self.calculate_sequences(reader, &mut sequences)?;
        }
        Ok(sequences)
    }

    pub fn extract_unbranching_paths(&self, nchunks: usize) -> io::Result<Vec<Sequence>> {
        let _scope = scope("UnbranchingPathExtractor::ExtractUnbranchingPaths", "");
        self.extract_unbranching_paths_from_readers(&mut self.origin.kmer_readers(nchunks)?)
    }

    fn extract_unbranching_paths_with_threads(
        &self,
        nchunks: usize,
        nthreads: usize,
    ) -> io::Result<Vec<Sequence>>
    where
        M: Sync,
    {
        let _scope = scope("UnbranchingPathExtractor::ExtractUnbranchingPaths", "");
        let mut readers = self.origin.kmer_readers(nchunks)?;
        if readers.len() <= 1 {
            return self.extract_unbranching_paths_from_readers(&mut readers);
        }

        let readers_per_worker = readers.len().div_ceil(nthreads);
        thread::scope(|scope| {
            let mut workers = Vec::new();
            for readers in readers.chunks_mut(readers_per_worker) {
                workers.push(thread::Builder::new().spawn_scoped(scope, move || {
                    self.extract_unbranching_paths_from_readers(readers)
                })?);
            }
            let partitions = workers
                .into_iter()
                .map(|worker| {
                    worker
                        .join()
                        .map_err(|_| io::Error::other("unbranching path worker panicked"))?
                })
                .collect::<io::Result<Vec<_>>>()?;

            // Contiguous chunks and launch-order joins preserve reader order.
            let mut partitions = partitions.into_iter();
            let mut sequences = partitions.next().unwrap_or_default();
            sequences.reserve(partitions.as_slice().iter().map(Vec::len).sum());
            sequences.extend(partitions.flatten());
            Ok(sequences)
        })
    }

    fn scan_loop_starts(
        &self,
        readers: Vec<RawKmerIterator<RtSeq>>,
    ) -> io::Result<Vec<KeyWithHash<'_, M>>> {
        let mut starts = Vec::new();
        for mut reader in readers {
            while let Some(words) = reader.next_record()? {
                let key = self
                    .origin
                    .construct_kwh(RtSeq::from_const_data(self.kmer_size, words));
                if !self.is_junction(&key) {
                    starts.push(key);
                }
            }
        }
        Ok(starts)
    }

    fn finish_loops<'k>(
        &self,
        starts: impl IntoIterator<Item = KeyWithHash<'k, M>>,
    ) -> io::Result<Vec<Sequence>>
    where
        M: 'k,
    {
        let mut result = Vec::new();
        let mut builder = SequenceBuilder::default();
        for key in starts {
            if self.is_junction(&key) {
                continue;
            }
            let minimal = self.find_minimal_kmer_in_loop(&key)?;
            for sequence in self.construct_loop_from_vertex(&minimal, &mut builder) {
                let reverse = sequence.reverse_complement();
                self.origin.remove_sequence(&sequence);
                result.push(if sequence < reverse {
                    reverse
                } else {
                    sequence
                });
            }
        }
        Ok(result)
    }

    pub fn collect_loops(&self, nchunks: usize) -> io::Result<Vec<Sequence>> {
        let _scope = scope("UnbranchingPathExtractor::CollectLoops", "");
        let starts = self.scan_loop_starts(self.origin.kmer_readers(nchunks)?)?;
        self.finish_loops(starts)
    }

    fn collect_loops_with_threads(
        &self,
        nchunks: usize,
        nthreads: usize,
    ) -> io::Result<Vec<Sequence>>
    where
        M: Sync,
    {
        let _scope = scope("UnbranchingPathExtractor::CollectLoops", "");
        let readers = self.origin.kmer_readers(nchunks)?;
        if nthreads <= 1 || readers.len() <= 1 {
            return self.finish_loops(self.scan_loop_starts(readers)?);
        }

        let readers_per_worker = readers.len().div_ceil(nthreads);
        let starts = thread::scope(|scope| {
            let mut workers = Vec::new();
            let mut readers = readers.into_iter();
            while readers.len() != 0 {
                let chunk = readers.by_ref().take(readers_per_worker).collect();
                workers.push(
                    thread::Builder::new()
                        .spawn_scoped(scope, move || self.scan_loop_starts(chunk))?,
                );
            }
            workers
                .into_iter()
                .map(|worker| {
                    worker
                        .join()
                        .map_err(|_| io::Error::other("perfect loop scan worker panicked"))?
                })
                .collect::<io::Result<Vec<_>>>()
        })?;

        // Consume candidates in reader order and clear each loop before choosing the next.
        self.finish_loops(starts.into_iter().flatten())
    }

    pub fn extract_unbranching_paths_and_loops(&self, nchunks: usize) -> io::Result<Vec<Sequence>> {
        let mut result = self.extract_unbranching_paths(nchunks)?;
        self.add_loops(&mut result, nchunks)?;
        Ok(result)
    }

    fn add_loops(&self, sequences: &mut Vec<Sequence>, nchunks: usize) -> io::Result<()> {
        self.origin.remove_sequences(sequences);
        sequences.extend(self.collect_loops(nchunks)?);
        Ok(())
    }
}

struct LinkRecord {
    hash_and_mask: u64,
    edge: EdgeId,
}

impl Default for LinkRecord {
    fn default() -> Self {
        Self {
            hash_and_mask: u64::MAX,
            edge: EdgeId::NONE,
        }
    }
}

impl LinkRecord {
    fn new(hash: u64, edge: EdgeId, is_start: bool, is_rc: bool) -> Self {
        Self {
            hash_and_mask: (hash << 2) | (u64::from(is_rc) << 1) | u64::from(is_start),
            edge,
        }
    }

    fn hash(&self) -> u64 {
        self.hash_and_mask >> 2
    }
    fn is_rc(&self) -> bool {
        self.hash_and_mask & 2 != 0
    }
    fn is_start(&self) -> bool {
        self.hash_and_mask & 1 != 0
    }
    fn is_invalid(&self) -> bool {
        self.hash_and_mask == u64::MAX && self.edge == EdgeId::NONE
    }

    fn edge_and_mask(&self) -> u64 {
        (self.edge.int_id() << 2) | (u64::from(self.is_rc()) << 1) | u64::from(self.is_start())
    }

    fn compare_by_vertex_kmer_edge_id_and_mask(&self, other: &Self) -> Ordering {
        (self.hash(), self.edge_and_mask()).cmp(&(other.hash(), other.edge_and_mask()))
    }
}

pub struct FastGraphFromSequencesConstructor<'a, M> {
    kmer_size: usize,
    origin: &'a DeBruijnExtensionIndex<M>,
}

impl<'a, M: MphfBackend> FastGraphFromSequencesConstructor<'a, M> {
    pub fn new(k: usize, origin: &'a DeBruijnExtensionIndex<M>) -> Self {
        Self {
            kmer_size: k,
            origin,
        }
    }

    fn link_record(&self, edge: EdgeId, kmer: RtSeq, is_start: bool) -> LinkRecord {
        let rc = !kmer;
        let (key, is_rc) = if kmer.less(&rc) {
            (kmer, false)
        } else {
            (rc, true)
        };
        let hash = self.origin.construct_kwh(key).idx() as u64;
        assert!(hash < (u64::MAX >> 2), "invalid extension index key");
        LinkRecord::new(hash, edge, is_start, is_rc)
    }

    fn start_link(&self, edge: EdgeId, sequence: &Sequence) -> LinkRecord {
        self.link_record(
            edge,
            RtSeq::from_sequence(self.kmer_size, sequence, 0),
            true,
        )
    }

    fn end_link(&self, edge: EdgeId, sequence: &Sequence) -> LinkRecord {
        self.link_record(
            edge,
            RtSeq::from_sequence(self.kmer_size, sequence, sequence.size() - self.kmer_size),
            false,
        )
    }

    fn collect_link_records(
        &self,
        helper: &mut ConstructionHelper<'_, DeBruijnDataMaster>,
        sequences: &[Sequence],
    ) -> Vec<LinkRecord> {
        let mut records = Vec::with_capacity(sequences.len() * 2);
        let min_id = helper.graph().min_id();
        for (i, sequence) in sequences.iter().enumerate() {
            let id = EdgeId::new(min_id + ((i as u64) << 1));
            let edge = helper.add_edge(DeBruijnEdgeData::new(sequence.clone()), id, EdgeId::NONE);
            records.push(self.start_link(edge, sequence));
            if helper.graph().conjugate_edge(edge) != edge {
                records.push(self.end_link(edge, sequence));
            } else {
                records.push(LinkRecord::default());
            }
        }
        records
    }

    fn link_edge(
        &self,
        helper: &mut ConstructionHelper<'_, DeBruijnDataMaster>,
        mut vertex: VertexId,
        record: &LinkRecord,
    ) {
        if record.is_rc() {
            vertex = helper.graph().conjugate_vertex(vertex);
        }
        if record.is_start() {
            helper.link_outgoing_edge(vertex, record.edge);
        } else {
            helper.link_incoming_edge(vertex, record.edge);
        }
    }

    pub fn construct_graph(&self, graph: &mut Graph, sequences: &[Sequence]) {
        graph.ereserve(sequences.len() * 2 + sequences.len() / 100);
        let mut records = {
            let _scope = scope("ConstructGraph::CollectLinkRecords", "");
            self.collect_link_records(&mut graph.get_construction_helper(), sequences)
        };
        {
            let _scope = scope("ConstructGraph::OrderLinkRecords", "");
            records.sort_unstable_by(LinkRecord::compare_by_vertex_kmer_edge_id_and_mask);
        }

        let mut groups = Vec::new();
        for (i, record) in records.iter().enumerate() {
            if (i == 0 || record.hash() != records[i - 1].hash()) && !record.is_invalid() {
                groups.push(i);
            }
        }
        // Perfect hash values can change between runs. Edge ID and orientation
        // choose a stable vertex creation order independent of the hash.
        {
            let _scope = scope("ConstructGraph::SortLinkRecords", "");
            groups.sort_unstable_by_key(|&index| records[index].edge_and_mask());
        }
        graph.vreserve(groups.len() * 2 + groups.len() / 100);
        let _scope = scope("ConstructGraph::ConnectGraph", "");
        let min_id = graph.min_id();
        let k = graph.k();
        let mut helper = graph.get_construction_helper();
        for (vertex_num, start) in groups.into_iter().enumerate() {
            let id = VertexId::new(min_id + ((vertex_num as u64) << 1));
            let vertex = helper.create_vertex(DeBruijnVertexData::new(k), id, VertexId::NONE);
            for record in records[start..]
                .iter()
                .take_while(|record| record.hash() == records[start].hash())
            {
                self.link_edge(&mut helper, vertex, record);
            }
        }
    }
}

pub struct DeBruijnGraphExtensionConstructor<'a, M> {
    graph: &'a mut Graph,
    origin: &'a DeBruijnExtensionIndex<M>,
    kmer_size: usize,
}

impl<'a, M: MphfBackend> DeBruijnGraphExtensionConstructor<'a, M> {
    pub fn new(graph: &'a mut Graph, origin: &'a DeBruijnExtensionIndex<M>) -> Self {
        let kmer_size = graph.k() as usize;
        assert_eq!(kmer_size, origin.k());
        Self {
            graph,
            origin,
            kmer_size,
        }
    }

    pub fn construct_graph(&mut self, keep_perfect_loops: bool, nthreads: usize) -> io::Result<()> {
        let nchunks = 16 * nthreads.max(1);
        let extractor = UnbranchingPathExtractor::new(self.origin, self.kmer_size);
        let edges = if keep_perfect_loops {
            extractor.extract_unbranching_paths_and_loops(nchunks)?
        } else {
            extractor.extract_unbranching_paths(nchunks)?
        };
        self.construct_from_edges(edges);
        Ok(())
    }

    /// Extracts independent reader partitions concurrently before linking the graph.
    pub fn construct_graph_parallel(
        &mut self,
        keep_perfect_loops: bool,
        nthreads: usize,
    ) -> io::Result<()>
    where
        M: Sync,
    {
        if nthreads <= 1 {
            return self.construct_graph(keep_perfect_loops, nthreads);
        }
        let nchunks = 16 * nthreads.max(1);
        let extractor = UnbranchingPathExtractor::new(self.origin, self.kmer_size);
        let mut edges = extractor.extract_unbranching_paths_with_threads(nchunks, nthreads)?;
        if keep_perfect_loops {
            self.origin
                .remove_sequences_with_threads(&edges, nthreads)?;
            edges.extend(extractor.collect_loops_with_threads(nchunks, nthreads)?);
        }
        self.construct_from_edges(edges);
        Ok(())
    }

    fn construct_from_edges(&mut self, mut edges: Vec<Sequence>) {
        {
            let _scope = scope("Sorting edges", "");
            edges.sort_unstable_by(|lhs, rhs| {
                if Sequence::raw_compare(lhs, rhs) {
                    Ordering::Less
                } else if Sequence::raw_compare(rhs, lhs) {
                    Ordering::Greater
                } else {
                    Ordering::Equal
                }
            });
        }
        FastGraphFromSequencesConstructor::new(self.kmer_size, self.origin)
            .construct_graph(self.graph, &edges);
    }
}
