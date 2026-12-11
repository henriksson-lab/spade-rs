// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use super::kmer_mph::kmer_splitters::KmerFilter;
use crate::common::adt::cqf::Cqf;
use crate::common::adt::cyclic_hash::{
    CyclicDigest, CyclicHash, SequenceHasher, SymmetricCyclicHash,
};
use crate::common::adt::hll::Hll;
use crate::common::io::reads::read_stream::ReadStream;
use crate::common::io::reads::read_stream_vector::ReadStreamList;
use crate::common::io::reads::single_read::{SingleRead, SingleReadSeq};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::sequence::Sequence;

pub type CqfKmerFilter = Cqf;

const STREAM_BATCH_SIZE: usize = 1_000_000;
const FIRST_REPORT_LOG_READ_COUNT: u32 = 15;

pub trait KmerCountingRead: Default {
    fn counting_sequence(&self) -> Sequence;
}

impl KmerCountingRead for SingleRead {
    fn counting_sequence(&self) -> Sequence {
        self.sequence(false)
    }
}

impl KmerCountingRead for SingleReadSeq {
    fn counting_sequence(&self) -> Sequence {
        self.sequence()
    }
}

pub trait RollingKmerHasher {
    type RollingDigest: Copy + Into<u64>;

    fn hash_kmer(&self, kmer: &RtSeq) -> Self::RollingDigest;
    fn update_kmer_hash(
        &self,
        digest: Self::RollingDigest,
        outgoing: u8,
        incoming: u8,
    ) -> Self::RollingDigest;
}

impl<H: SequenceHasher, const PRECISION: u32> RollingKmerHasher for CyclicHash<H, PRECISION> {
    type RollingDigest = u64;

    fn hash_kmer(&self, kmer: &RtSeq) -> Self::RollingDigest {
        self.hash((0..kmer.size()).map(|index| kmer.get(index)))
    }

    fn update_kmer_hash(&self, digest: u64, outgoing: u8, incoming: u8) -> u64 {
        self.hash_update(digest, outgoing, incoming)
    }
}

impl<H: SequenceHasher> RollingKmerHasher for SymmetricCyclicHash<H> {
    type RollingDigest = CyclicDigest;

    fn hash_kmer(&self, kmer: &RtSeq) -> Self::RollingDigest {
        self.hash((0..kmer.size()).map(|index| kmer.get(index)))
    }

    fn update_kmer_hash(&self, digest: CyclicDigest, outgoing: u8, incoming: u8) -> CyclicDigest {
        self.hash_update(digest, outgoing, incoming)
    }
}

pub trait KmerProcessor {
    fn process_kmer(&mut self, kmer: &RtSeq, hash: u64) -> io::Result<()>;
}

pub struct KmerSequenceProcessor<'a, H, P, F> {
    hasher: &'a H,
    processor: &'a mut P,
    filter: &'a F,
}

impl<'a, H: RollingKmerHasher, P: KmerProcessor, F: KmerFilter> KmerSequenceProcessor<'a, H, P, F> {
    pub fn new(hasher: &'a H, processor: &'a mut P, filter: &'a F) -> Self {
        Self {
            hasher,
            processor,
            filter,
        }
    }

    pub fn process_sequence(&mut self, sequence: &Sequence, k: usize) -> io::Result<()> {
        debug_assert!((1..=RtSeq::MAX_SIZE).contains(&k) && sequence.size() >= k);
        let mut kmer = RtSeq::from_sequence(k, sequence, 0) >> b'A';
        let mut hash = self.hasher.hash_kmer(&kmer);
        for index in k - 1..sequence.size() {
            let incoming = sequence.get(index);
            hash = self.hasher.update_kmer_hash(hash, kmer.get(0), incoming);
            kmer.shift_left_this(incoming);
            if self.filter.filter(&kmer) {
                self.processor.process_kmer(&kmer, hash.into())?;
            }
        }
        Ok(())
    }
}

pub struct HllProcessor<'a> {
    hll: &'a mut Hll,
}

impl<'a> HllProcessor<'a> {
    pub fn new(hll: &'a mut Hll) -> Self {
        Self { hll }
    }
}

impl KmerProcessor for HllProcessor<'_> {
    fn process_kmer(&mut self, _kmer: &RtSeq, hash: u64) -> io::Result<()> {
        self.hll.add(hash);
        Ok(())
    }
}

pub fn fill_from_stream<R, H, P, F>(
    stream: &mut ReadStream<'_, R>,
    hasher: &H,
    processor: &mut P,
    k: usize,
    max_read_count: usize,
    filter: &F,
) -> io::Result<usize>
where
    R: KmerCountingRead,
    H: RollingKmerHasher,
    P: KmerProcessor,
    F: KmerFilter,
{
    validate_k(k)?;
    let mut reads = 0;
    let mut processor = KmerSequenceProcessor::new(hasher, processor, filter);
    let mut read = R::default();
    while !stream.eof() {
        stream.read(&mut read)?;
        reads += 1;
        let sequence = read.counting_sequence();
        if sequence.size() < k {
            continue;
        }
        processor.process_sequence(&sequence, k)?;
        if reads >= max_read_count {
            break;
        }
    }
    Ok(reads)
}

pub struct CqfProcessor<'a> {
    cqf: &'a CqfKmerFilter,
    local_cqf: &'a mut CqfKmerFilter,
    threshold: u64,
}

impl<'a> CqfProcessor<'a> {
    pub fn new(cqf: &'a CqfKmerFilter, local_cqf: &'a mut CqfKmerFilter, threshold: u64) -> Self {
        Self {
            cqf,
            local_cqf,
            threshold,
        }
    }

    fn fail_full(location: &str) -> io::Error {
        io::Error::other(format!(
            "CQF overflow during {location}. The k-mer estimate was too low for coverage filtering"
        ))
    }
}

impl KmerProcessor for CqfProcessor<'_> {
    fn process_kmer(&mut self, _kmer: &RtSeq, hash: u64) -> io::Result<()> {
        if self.cqf.add_capped(hash, self.threshold, true, false) {
            return Ok(());
        }
        if self.cqf.full() {
            return Err(Self::fail_full("coverage filtering (main CQF)"));
        }

        if !self
            .local_cqf
            .add_capped(hash, self.threshold, false, false)
            && self.local_cqf.full()
        {
            return Err(Self::fail_full("coverage filtering (local CQF)"));
        }
        if self.local_cqf.insertions() as u64 > self.local_cqf.slots() / 2
            && !self.cqf.merge(self.local_cqf)
        {
            return Err(Self::fail_full("coverage filtering (merge into main CQF)"));
        }
        Ok(())
    }
}

pub struct HllFiller<'a, H, F> {
    hasher: &'a H,
    filter: &'a F,
    k: usize,
    reads: Vec<usize>,
    stop_after_log_read_count: AtomicU32,
}

impl<'a, H: RollingKmerHasher + Sync, F: KmerFilter + Sync> HllFiller<'a, H, F> {
    pub fn new(worker_count: usize, hasher: &'a H, filter: &'a F, k: usize) -> Self {
        Self {
            hasher,
            filter,
            k,
            reads: vec![0; worker_count],
            stop_after_log_read_count: AtomicU32::new(FIRST_REPORT_LOG_READ_COUNT),
        }
    }

    pub fn processed_reads(&self) -> usize {
        self.reads.iter().sum()
    }

    fn run<R: KmerCountingRead + Send>(
        &mut self,
        stream: &mut ReadStream<'_, R>,
        hlls: &mut [Hll],
    ) -> io::Result<()> {
        let stop = AtomicBool::new(false);
        let stop_after_log_read_count = &self.stop_after_log_read_count;
        let (hasher, filter, k) = (self.hasher, self.filter, self.k);
        let (sender, receiver) = mpsc::sync_channel(2 * self.reads.len().next_power_of_two());
        let receiver = Arc::new(Mutex::new(receiver));

        thread::scope(|scope| {
            let mut workers = Vec::with_capacity(self.reads.len());
            for (reads, hll) in self.reads.iter_mut().zip(hlls) {
                let (receiver, stop) = (Arc::clone(&receiver), &stop);
                workers.push(scope.spawn(move || {
                    let mut processor = HllProcessor::new(hll);
                    let mut processor = KmerSequenceProcessor::new(hasher, &mut processor, filter);
                    loop {
                        let received = receiver.lock().expect("HLL reader queue").recv();
                        let Ok(read) = received else {
                            return Ok::<(), io::Error>(());
                        };
                        *reads += 1;
                        let sequence = R::counting_sequence(&read);
                        if sequence.size() < k {
                            continue;
                        }
                        processor.process_sequence(&sequence, k)?;
                        let previous = stop_after_log_read_count.load(Ordering::Relaxed);
                        if reads.checked_shr(previous).unwrap_or_default() != 0 {
                            stop_after_log_read_count.fetch_add(1, Ordering::Relaxed);
                            stop.store(true, Ordering::Relaxed);
                        }
                    }
                }));
            }

            drop(receiver);
            let result = (|| {
                while !stop.load(Ordering::Relaxed) && !stream.eof() {
                    let mut read = R::default();
                    stream.read(&mut read)?;
                    sender
                        .send(read)
                        .map_err(|_| io::Error::other("HLL workers stopped"))?;
                }
                Ok(())
            })();
            drop(sender);
            for worker in workers {
                worker.join().expect("HLL worker panicked")?;
            }
            result
        })
    }
}

pub fn estimate_cardinality_for_one_stream<R, H, F>(
    k: usize,
    streams: &mut ReadStreamList<'_, R>,
    hasher: &H,
    filter: &F,
) -> io::Result<usize>
where
    R: KmerCountingRead + Send,
    H: RollingKmerHasher + Sync,
    F: KmerFilter + Sync,
{
    let worker_count = thread::available_parallelism().map_or(1, usize::from);
    estimate_cardinality_for_one_stream_with_threads(k, streams, hasher, filter, worker_count)
}

pub fn estimate_cardinality_for_one_stream_with_threads<R, H, F>(
    k: usize,
    streams: &mut ReadStreamList<'_, R>,
    hasher: &H,
    filter: &F,
    worker_count: usize,
) -> io::Result<usize>
where
    R: KmerCountingRead + Send,
    H: RollingKmerHasher + Sync,
    F: KmerFilter + Sync,
{
    validate_k(k)?;
    if worker_count == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "worker count must be positive",
        ));
    }
    streams.reset()?;
    let mut hlls = (0..worker_count).map(|_| Hll::new()).collect::<Vec<_>>();
    let mut filler = HllFiller::new(worker_count, hasher, filter, k);
    for stream in streams {
        while !stream.eof() {
            filler.run(stream, &mut hlls)?;
        }
    }
    Ok(merge_hlls(hlls).cardinality() as usize)
}

pub fn estimate_cardinality_upper_bound<R, H, F>(
    k: usize,
    streams: &mut ReadStreamList<'_, R>,
    hasher: &H,
    filter: &F,
) -> io::Result<usize>
where
    R: KmerCountingRead,
    H: RollingKmerHasher + Sync,
    F: KmerFilter + Sync,
{
    validate_k(k)?;
    let mut hlls = (0..streams.size()).map(|_| Hll::new()).collect::<Vec<_>>();
    streams.reset()?;
    while !streams.eof() {
        thread::scope(|scope| {
            let mut workers = Vec::with_capacity(streams.size());
            for (stream, hll) in streams.iter_mut().zip(&mut hlls) {
                workers.push(scope.spawn(move || {
                    let mut processor = HllProcessor::new(hll);
                    fill_from_stream(stream, hasher, &mut processor, k, STREAM_BATCH_SIZE, filter)
                }));
            }
            for worker in workers {
                worker.join().expect("HLL worker panicked")?;
            }
            Ok::<(), io::Error>(())
        })?;
    }
    Ok(merge_hlls(hlls).upper_bound_cardinality() as usize)
}

pub fn fill_coverage_histogram<R, H, F>(
    cqf: &Cqf,
    k: usize,
    hasher: &H,
    streams: &mut ReadStreamList<'_, R>,
    threshold: u64,
    filter: &F,
) -> io::Result<()>
where
    R: KmerCountingRead,
    H: RollingKmerHasher + Sync,
    F: KmerFilter + Sync,
{
    validate_k(k)?;
    // The local filter shares the main filter's hash range. Preserve the
    // requested local size whenever eight remainder bits fit in that range.
    let local_slots = 1 << (cqf.hash_bits().saturating_sub(8)).min(16);
    let mut local_cqfs = (0..streams.size())
        .map(|_| Cqf::with_slots(local_slots, cqf.hash_bits()))
        .collect::<io::Result<Vec<_>>>()?;
    streams.reset()?;
    while !streams.eof() {
        thread::scope(|scope| {
            let mut workers = Vec::with_capacity(streams.size());
            for (stream, local_cqf) in streams.iter_mut().zip(&mut local_cqfs) {
                workers.push(scope.spawn(move || {
                    let mut processor = CqfProcessor::new(cqf, local_cqf, threshold);
                    fill_from_stream(stream, hasher, &mut processor, k, STREAM_BATCH_SIZE, filter)
                }));
            }
            for worker in workers {
                worker.join().expect("CQF worker panicked")?;
            }
            Ok::<(), io::Error>(())
        })?;
    }
    for local_cqf in &mut local_cqfs {
        if !cqf.merge(local_cqf) {
            return Err(CqfProcessor::fail_full("merge of local filters"));
        }
    }
    Ok(())
}

fn merge_hlls(hlls: Vec<Hll>) -> Hll {
    let mut states = hlls.into_iter();
    let mut merged = states.next().unwrap_or_else(Hll::new);
    for hll in states {
        merged.merge(&hll);
    }
    merged
}

fn validate_k(k: usize) -> io::Result<()> {
    if (1..=RtSeq::MAX_SIZE).contains(&k) {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "k is outside the packed k-mer size range",
        ))
    }
}
