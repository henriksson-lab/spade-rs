// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::ops::{Deref, DerefMut};

use super::kmer_buckets::KmerSegmentPolicy;
use super::kmer_splitter::{KmerBufferLane, KmerSortingSplitter, KmerSplitter, RawKmers};
use crate::common::io::kmers::mmapped_reader::MmappedFileRecordArrayIterator;
use crate::common::io::reads::read_stream::ReadStream;
use crate::common::io::reads::read_stream_vector::ReadStreamList;
use crate::common::io::reads::single_read::{SingleRead, SingleReadSeq};
use crate::common::kmer_index::ph_map::storing_traits::{
    InvertableStoring, SimpleStoring, StoringTypeFilter,
};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::seq_common::SeqElementType;
use crate::common::sequence::sequence::Sequence;
use crate::common::utils::filesystem::temporary::TmpDir;

pub type RtSeqKmerSplitter = KmerSortingSplitter<RtSeq>;

pub trait KmerFilter {
    fn filter(&self, kmer: &RtSeq) -> bool;
}

impl<F: Fn(&RtSeq) -> bool> KmerFilter for F {
    fn filter(&self, kmer: &RtSeq) -> bool {
        self(kmer)
    }
}

impl KmerFilter for StoringTypeFilter<SimpleStoring> {
    fn filter(&self, kmer: &RtSeq) -> bool {
        self.accepts(kmer)
    }
}

impl KmerFilter for StoringTypeFilter<InvertableStoring> {
    fn filter(&self, kmer: &RtSeq) -> bool {
        self.accepts(kmer)
    }
}

pub struct DeBruijnKmerSplitter<F> {
    sorting: RtSeqKmerSplitter,
    kmer_filter: F,
    read_buffer_size: usize,
}

impl<F> DeBruijnKmerSplitter<F> {
    pub fn new(work_dir: TmpDir, k: usize, kmer_filter: F, read_buffer_size: usize) -> Self {
        Self {
            sorting: RtSeqKmerSplitter::new(work_dir, k),
            kmer_filter,
            read_buffer_size,
        }
    }

    pub fn prepare_buffers(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        if self.k() > RtSeq::MAX_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "target k exceeds packed k-mer capacity",
            ));
        }
        self.sorting
            .prepare_buffers(num_files, nthreads, self.read_buffer_size)
    }
}

impl<F: KmerFilter> DeBruijnKmerSplitter<F> {
    pub fn fill_buffer_from_sequence(&mut self, seq: &Sequence, thread_id: usize) -> bool {
        fill_sequence(seq, self.sorting.k(), &self.kmer_filter, |kmer| {
            self.sorting.push_back_internal(kmer, thread_id)
        })
    }

    /// Matches the C++ overload of FillBufferFromSequence for runtime k-mers.
    pub fn fill_buffer_from_runtime_seq(&mut self, seq: &RtSeq, thread_id: usize) -> bool {
        fill_runtime_seq(seq, self.sorting.k(), &self.kmer_filter, |kmer| {
            self.sorting.push_back_internal(kmer, thread_id)
        })
    }
}

impl<F> Deref for DeBruijnKmerSplitter<F> {
    type Target = RtSeqKmerSplitter;

    fn deref(&self) -> &Self::Target {
        &self.sorting
    }
}

impl<F> DerefMut for DeBruijnKmerSplitter<F> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.sorting
    }
}

pub(crate) fn fill_sequence(
    seq: &Sequence,
    k: usize,
    filter: &impl KmerFilter,
    mut push: impl FnMut(&RtSeq) -> bool,
) -> bool {
    if k == 0 || seq.size() < k {
        return false;
    }

    let mut kmer: RtSeq = seq.start_runtime(k);
    kmer >>= b'A';
    let mut stop = false;
    for j in k - 1..seq.size() {
        kmer <<= seq.get(j);
        if !filter.filter(&kmer) {
            continue;
        }
        stop |= push(&kmer);
    }
    stop
}

fn fill_runtime_seq(
    seq: &RtSeq,
    k: usize,
    filter: &impl KmerFilter,
    mut push: impl FnMut(&RtSeq) -> bool,
) -> bool {
    if k == 0 || seq.size() < k {
        return false;
    }

    let mut kmer = seq.start(k) >> b'A';
    let mut stop = false;
    for j in k - 1..seq.size() {
        kmer <<= seq.get(j);
        if !filter.filter(&kmer) {
            continue;
        }
        stop |= push(&kmer);
    }
    stop
}

/// Read types supplying an owned or shared sequence for splitting.
pub trait SplitterRead: Default {
    fn sequence(&self) -> Sequence;
}

impl SplitterRead for SingleRead {
    fn sequence(&self) -> Sequence {
        SingleRead::sequence(self, false)
    }
}

impl SplitterRead for SingleReadSeq {
    fn sequence(&self) -> Sequence {
        SingleReadSeq::sequence(self)
    }
}

pub struct DeBruijnReadKmerSplitter<'a, 'r, R, F> {
    splitter: DeBruijnKmerSplitter<F>,
    streams: &'a mut ReadStreamList<'r, R>,
}

impl<'a, 'r, R, F> DeBruijnReadKmerSplitter<'a, 'r, R, F> {
    pub fn new(
        work_dir: TmpDir,
        k: usize,
        streams: &'a mut ReadStreamList<'r, R>,
        read_buffer_size: usize,
        filter: F,
    ) -> Self {
        Self {
            splitter: DeBruijnKmerSplitter::new(work_dir, k, filter, read_buffer_size),
            streams,
        }
    }
}

impl<R: SplitterRead, F: KmerFilter + Sync> KmerSplitter<RtSeq>
    for DeBruijnReadKmerSplitter<'_, '_, R, F>
{
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        let out = self.splitter.prepare_buffers(num_files, nthreads)?;
        let k = self.splitter.sorting.k();
        let filter = &self.splitter.kmer_filter;

        self.streams.reset()?;
        while !self.streams.eof() {
            let mut streams: Vec<_> = self.streams.iter_mut().collect();
            self.splitter
                .sorting
                .for_each_lane(&mut streams, |lane, stream| {
                    fill_buffer_from_stream(stream, lane, k, filter)
                })?;
            self.splitter.sorting.dump_buffers(&out)?;
        }

        self.splitter.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.splitter.kmer_size()
    }

    fn k(&self) -> usize {
        self.splitter.k()
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<RtSeq> {
        self.splitter.bucket_policy()
    }
}

fn fill_buffer_from_stream<R: SplitterRead>(
    stream: &mut ReadStream<'_, R>,
    lane: &mut KmerBufferLane<'_, RtSeq>,
    k: usize,
    filter: &impl KmerFilter,
) -> io::Result<usize> {
    let mut read = R::default();
    let mut reads = 0;
    while !stream.eof() {
        stream.read(&mut read)?;
        reads += 1;
        if fill_sequence(&read.sequence(), k, filter, |kmer| lane.push_sequence(kmer)) {
            break;
        }
    }
    Ok(reads)
}

/// Lending input for packed k-mer ranges. Each record is consumed before
/// another one is borrowed from the same range.
pub trait PackedKmerInput: Send {
    fn good(&self) -> bool;
    fn next_record(&mut self) -> io::Result<Option<&[SeqElementType]>>;
}

impl PackedKmerInput for MmappedFileRecordArrayIterator<SeqElementType> {
    fn good(&self) -> bool {
        MmappedFileRecordArrayIterator::good(self)
    }

    fn next_record(&mut self) -> io::Result<Option<&[SeqElementType]>> {
        MmappedFileRecordArrayIterator::next_record(self)
    }
}

impl PackedKmerInput for std::slice::ChunksExact<'_, SeqElementType> {
    fn good(&self) -> bool {
        self.len() != 0
    }

    fn next_record(&mut self) -> io::Result<Option<&[SeqElementType]>> {
        Ok(self.next())
    }
}

struct KmerRange<I> {
    input: I,
    pending: Option<RtSeq>,
}

impl<I: PackedKmerInput> KmerRange<I> {
    fn good(&self) -> bool {
        self.pending.is_some() || self.input.good()
    }
}

pub struct DeBruijnKmerKmerSplitter<F, I> {
    splitter: DeBruijnKmerSplitter<F>,
    k_source: usize,
    kmers: Vec<KmerRange<I>>,
    add_rc: bool,
}

impl<F: Default, I> DeBruijnKmerKmerSplitter<F, I> {
    pub fn new(
        work_dir: TmpDir,
        k_target: usize,
        k_source: usize,
        add_rc: bool,
        read_buffer_size: usize,
    ) -> Self {
        Self {
            splitter: DeBruijnKmerSplitter::new(work_dir, k_target, F::default(), read_buffer_size),
            k_source,
            kmers: Vec::new(),
            add_rc,
        }
    }

    pub fn add_kmers(&mut self, input: I) {
        self.kmers.push(KmerRange {
            input,
            pending: None,
        });
    }
}

impl<F: KmerFilter + Sync, I: PackedKmerInput> KmerSplitter<RtSeq>
    for DeBruijnKmerKmerSplitter<F, I>
{
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        if self.k_source == 0 || self.k_source > RtSeq::MAX_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid source k-mer length",
            ));
        }
        let out = self.splitter.prepare_buffers(num_files, nthreads)?;
        let k_target = self.splitter.k();
        let k_source = self.k_source;
        let add_rc = self.add_rc;
        let filter = &self.splitter.kmer_filter;

        while self.kmers.iter().any(KmerRange::good) {
            self.splitter
                .sorting
                .for_each_lane(&mut self.kmers, |lane, range| {
                    fill_buffer_from_kmers(range, lane, k_source, k_target, add_rc, filter)
                })?;
            self.splitter.sorting.dump_buffers(&out)?;
        }

        self.kmers.clear();
        self.splitter.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.splitter.kmer_size()
    }

    fn k(&self) -> usize {
        self.splitter.k()
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<RtSeq> {
        self.splitter.bucket_policy()
    }
}

fn fill_buffer_from_kmers(
    range: &mut KmerRange<impl PackedKmerInput>,
    lane: &mut KmerBufferLane<'_, RtSeq>,
    k_source: usize,
    k_target: usize,
    add_rc: bool,
    filter: &impl KmerFilter,
) -> io::Result<usize> {
    let mut seqs = 0;
    loop {
        let nucls = if let Some(pending) = range.pending.take() {
            pending
        } else if let Some(record) = range.input.next_record()? {
            RtSeq::from_const_data(k_source, record)
        } else {
            return Ok(seqs);
        };
        seqs += 1;

        let mut stop = fill_runtime_seq(&nucls, k_target, filter, |kmer| lane.push_sequence(kmer));
        if add_rc {
            stop |= fill_runtime_seq(&!nucls, k_target, filter, |kmer| lane.push_sequence(kmer));
        }
        if stop {
            // The upstream break skips the range iterator's increment.
            range.pending = Some(nucls);
            return Ok(seqs);
        }
    }
}
