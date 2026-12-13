// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::collections::VecDeque;
use std::io::{self, Read, Write};
use std::ops::{Index, IndexMut};
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;

use bytemuck::{cast_slice, cast_slice_mut};

use crate::common::adt::{cqf::Cqf, hll::Hll};
use crate::common::io::binary::NativeValue;
use crate::common::io::reads::{
    file_read_flags::{FileReadFlags, OffsetType},
    file_reader::FileReadStream,
    read_stream::ReadStreamSource,
    single_read::SingleRead,
};
use crate::common::kmer_index::kmer_mph::{
    boophf::Boophf,
    kmer_buckets::KmerSegmentPolicy,
    kmer_index::{INVALID_IDX, KmerIndex},
    kmer_index_builder::{KmerCounter, KmerDiskCounter, KmerDiskStorage, KmerIndexBuilder},
    kmer_splitter::{KmerBufferLane, KmerSortingSplitter, KmerSplitter, RawKmers},
};
use crate::common::utils::memory_limit::get_memory_limit;

use super::config_struct_hammer::HammerConfig;
use super::globals::QualityProbabilities;
use super::kmer_stat::{K, Kmer, KmerStat};
use super::valid_kmer_generator::ValidKmerGenerator;

pub type HammerKmerIndex = KmerIndex<Kmer, Boophf>;

#[derive(Default)]
pub struct KmerData {
    kmers: Vec<u64>,
    data: Vec<KmerStat>,
    kmer_push_back_buffer: Vec<Kmer>,
    push_back_buffer: Vec<KmerStat>,
    index: HammerKmerIndex,
}

impl KmerData {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn size(&self) -> usize {
        self.kmers.len() + self.push_back_buffer.len()
    }

    pub fn is_empty(&self) -> bool {
        self.size() == 0
    }

    pub fn clear(&mut self) {
        *self = Self::new();
    }

    pub fn push_back(&mut self, kmer: Kmer, stat: KmerStat) -> usize {
        assert_eq!(
            self.data.len(),
            self.kmers.len(),
            "initialize indexed k-mer statistics before appending"
        );
        self.push_back_buffer.push(stat);
        self.kmer_push_back_buffer.push(kmer);
        self.size() - 1
    }

    pub fn kmer(&self, index: usize) -> Kmer {
        if let Some(word) = self.kmers.get(index) {
            Kmer::from_const_data(K as u32, std::slice::from_ref(word))
        } else {
            self.kmer_push_back_buffer[index - self.kmers.len()]
        }
    }

    pub fn checking_seq_idx(&self, kmer: Kmer) -> usize {
        let index = self.seq_idx(kmer);
        if index < self.size() && kmer == self.kmer(index) {
            index
        } else {
            INVALID_IDX
        }
    }

    pub fn seq_idx(&self, kmer: Kmer) -> usize {
        self.index.seq_idx(&kmer)
    }

    pub fn binary_write(&self, output: &mut impl Write) -> io::Result<()> {
        write_stats(output, &self.data)?;
        write_stats(output, &self.push_back_buffer)?;
        for kmer in &self.kmer_push_back_buffer {
            kmer.data()[0].write_raw(output)?;
        }
        self.index.serialize(output)?;
        self.kmers.len().write_raw(output)?;
        output.write_all(cast_slice(&self.kmers))
    }

    pub fn binary_read(&mut self, input: &mut impl Read, _filename: &Path) -> io::Result<()> {
        let data = read_stats(input)?;
        let push_back_buffer = read_stats(input)?;
        let mut kmer_push_back_buffer = Vec::new();
        kmer_push_back_buffer
            .try_reserve_exact(push_back_buffer.len())
            .map_err(io::Error::other)?;
        for _ in &push_back_buffer {
            let word = u64::read_raw(input)?;
            kmer_push_back_buffer.push(Kmer::from_const_data(K as u32, &[word]));
        }
        let mut index = HammerKmerIndex::new();
        index.deserialize(input)?;
        let length = usize::read_raw(input)?;
        if length != index.size()
            || (!data.is_empty() && data.len() != length)
            || (data.is_empty() && !push_back_buffer.is_empty())
        {
            return Err(invalid_data(
                "inconsistent Hammer k-mer checkpoint dimensions",
            ));
        }
        let mut kmers = Vec::new();
        kmers.try_reserve_exact(length).map_err(io::Error::other)?;
        kmers.resize(length, 0);
        input.read_exact(cast_slice_mut(&mut kmers))?;
        *self = Self {
            kmers,
            data,
            kmer_push_back_buffer,
            push_back_buffer,
            index,
        };
        Ok(())
    }
}

impl Index<usize> for KmerData {
    type Output = KmerStat;

    fn index(&self, index: usize) -> &KmerStat {
        if index < self.data.len() {
            &self.data[index]
        } else {
            &self.push_back_buffer[index - self.data.len()]
        }
    }
}

impl IndexMut<usize> for KmerData {
    fn index_mut(&mut self, index: usize) -> &mut KmerStat {
        if index < self.data.len() {
            &mut self.data[index]
        } else {
            &mut self.push_back_buffer[index - self.data.len()]
        }
    }
}

impl Index<Kmer> for KmerData {
    type Output = KmerStat;

    fn index(&self, kmer: Kmer) -> &KmerStat {
        &self[self.seq_idx(kmer)]
    }
}

impl IndexMut<Kmer> for KmerData {
    fn index_mut(&mut self, kmer: Kmer) -> &mut KmerStat {
        let index = self.seq_idx(kmer);
        &mut self[index]
    }
}

fn invalid_data(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

const STAT_BYTES: usize = 2 * size_of::<u32>() + 2 * size_of::<u64>();

fn write_stats(output: &mut impl Write, stats: &[KmerStat]) -> io::Result<()> {
    stats.len().write_raw(output)?;
    for stat in stats {
        let mut raw = [0; STAT_BYTES];
        stat.bin_write(&mut raw.as_mut_slice())?;
        // KMerData writes the memory layout. KMerStat's own archive writes the lock word first.
        raw[..8].rotate_left(4);
        output.write_all(&raw)?;
    }
    Ok(())
}

fn read_stats(input: &mut impl Read) -> io::Result<Vec<KmerStat>> {
    let count = usize::read_raw(input)?;
    let mut stats = Vec::new();
    stats.try_reserve_exact(count).map_err(io::Error::other)?;
    let mut raw = [0; STAT_BYTES];
    for _ in 0..count {
        input.read_exact(&mut raw)?;
        raw[..8].rotate_left(4);
        let mut stat = KmerStat::default();
        stat.bin_read(&mut raw.as_slice())?;
        stats.push(stat);
    }
    Ok(stats)
}

type KmerGenerator<'a> = ValidKmerGenerator<'a, K, 1>;
const READS_PER_LANE: usize = 512;

fn trimmed_generator<'a>(
    read: &'a SingleRead,
    probabilities: &'a QualityProbabilities,
    threshold: i32,
) -> (KmerGenerator<'a>, Option<&'a [u8]>) {
    let (sequence, quality) = trim_ns_and_bad_quality(read, threshold);
    (
        KmerGenerator::from_sequence(sequence, quality, probabilities, 2),
        quality,
    )
}

pub(super) fn trim_ns_and_bad_quality(read: &SingleRead, threshold: i32) -> (&[u8], Option<&[u8]>) {
    let range = trimmed_read_range(read, threshold);
    let quality = read.get_quality_string();
    (
        &read.get_sequence_string()[range.clone()],
        (!quality.is_empty()).then(|| &quality[range]),
    )
}

pub(super) fn trimmed_read_range(read: &SingleRead, threshold: i32) -> std::ops::Range<usize> {
    let seq = read.get_sequence_string();
    let quality = read.get_quality_string();
    let acceptable = |index: usize| {
        seq[index] != b'N' && i32::from(quality.get(index).copied().unwrap_or(0) as i8) > threshold
    };
    let Some(start) = (0..seq.len()).find(|&index| acceptable(index)) else {
        return 0..0;
    };
    let last = (start..seq.len())
        .rfind(|&index| acceptable(index))
        .expect("first good base exists");
    // Upstream tests the right bound against the size after removing the left bases.
    let end = if last + 1 < (seq.len() - start).saturating_sub(start) {
        last + 1
    } else {
        seq.len()
    };
    start..end
}

pub(super) struct HammerReadStream {
    stream: FileReadStream,
    custom_offset: u8,
}

impl HammerReadStream {
    pub(super) fn new(path: &Path, config: &HammerConfig) -> io::Result<Self> {
        let (offset, custom_offset) = match config.input_qvoffset {
            33 => (OffsetType::PhredOffset, 0),
            64 => (OffsetType::SolexaOffset, 0),
            offset => (OffsetType::UnknownOffset, offset as u8),
        };
        let flags = FileReadFlags::new(offset, true, false, true, false);
        Ok(Self {
            stream: FileReadStream::new(path, flags)?,
            custom_offset,
        })
    }

    pub(super) fn read_next(&mut self) -> io::Result<Option<SingleRead>> {
        if self.stream.eof() {
            return Ok(None);
        }

        let mut read = SingleRead::default();
        self.stream.read(&mut read)?;
        if self.custom_offset != 0 && !read.get_quality_string().is_empty() {
            let qualities = read
                .get_quality_string()
                .iter()
                .map(|&quality| quality.wrapping_sub(self.custom_offset))
                .collect();
            read = SingleRead::with_quality(
                read.name().to_vec(),
                read.comment().to_vec(),
                read.get_sequence_string().to_vec(),
                qualities,
                (0, 0),
                false,
            )?;
        }
        Ok(Some(read))
    }

    fn fill_chunk(&mut self, chunk: &mut VecDeque<SingleRead>) -> io::Result<()> {
        while chunk.len() < READS_PER_LANE {
            let Some(read) = self.read_next()? else {
                break;
            };
            chunk.push_back(read);
        }
        Ok(())
    }
}

pub(super) fn for_each_read_batch<S: Send>(
    config: &HammerConfig,
    lanes: &mut [S],
    process: impl Fn(&mut S, &SingleRead) + Sync,
) -> io::Result<()> {
    let mut batches: Vec<_> = (0..lanes.len()).map(|_| VecDeque::new()).collect();
    for path in config.dataset.reads() {
        let mut input = HammerReadStream::new(path, config)?;
        while !input.stream.eof() {
            for batch in &mut batches {
                input.fill_chunk(batch)?;
            }
            thread::scope(|scope| {
                for (lane, batch) in lanes.iter_mut().zip(&mut batches) {
                    if !batch.is_empty() {
                        let process = &process;
                        scope.spawn(move || {
                            for read in batch.drain(..) {
                                process(lane, &read);
                            }
                        });
                    }
                }
            });
        }
    }
    Ok(())
}

pub struct KmerComparator;

impl KmerComparator {
    pub fn less(&self, lhs: &Kmer, rhs: &Kmer) -> bool {
        lhs.data() < rhs.data()
    }
}

struct BufferFiller<'a, F> {
    filter: &'a F,
    probabilities: &'a QualityProbabilities,
    threshold: i32,
}

impl<F: Fn(&Kmer) -> bool> BufferFiller<'_, F> {
    fn process(&self, read: &SingleRead, lane: &mut KmerBufferLane<'_, Kmer>) -> bool {
        let (mut generator, _) = trimmed_generator(read, self.probabilities, self.threshold);
        let mut stop = false;
        while generator.has_more() {
            let kmer = *generator.kmer();
            if (self.filter)(&kmer) {
                stop |= lane.push_sequence(&kmer);
                stop |= lane.push_sequence(&!kmer);
            }
            generator.advance();
        }
        stop
    }
}

struct HammerFilteringKmerSplitter<'a, F> {
    sorting: KmerSortingSplitter<Kmer>,
    config: &'a HammerConfig,
    filter: F,
}

impl<'a, F> HammerFilteringKmerSplitter<'a, F> {
    fn new(config: &'a HammerConfig, filter: F) -> io::Result<Self> {
        let sorting = KmerSortingSplitter::from_path(&config.input_working_dir, K)?;
        Ok(Self {
            sorting,
            config,
            filter,
        })
    }
}

impl<F: Fn(&Kmer) -> bool + Sync> KmerSplitter<Kmer> for HammerFilteringKmerSplitter<'_, F> {
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        let out =
            self.sorting
                .prepare_buffers(num_files, nthreads, self.config.count_split_buffer)?;
        let probabilities = QualityProbabilities::default();
        let filler = BufferFiller {
            filter: &self.filter,
            probabilities: &probabilities,
            threshold: self.config.input_trim_quality,
        };
        let mut buffers: Vec<_> = (0..nthreads).map(|_| VecDeque::new()).collect();

        for path in self.config.dataset.reads() {
            let mut input = HammerReadStream::new(path, self.config)?;
            while !input.stream.eof() || buffers.iter().any(|buffer| !buffer.is_empty()) {
                for buffer in &mut buffers {
                    input.fill_chunk(buffer)?;
                }
                self.sorting.for_each_lane(&mut buffers, |lane, buffer| {
                    let mut processed = 0;
                    while let Some(read) = buffer.pop_front() {
                        processed += 1;
                        if filler.process(&read, lane) {
                            break;
                        }
                    }
                    Ok(processed)
                })?;
                self.sorting.dump_buffers(&out)?;
            }
        }
        self.sorting.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.sorting.kmer_size()
    }

    fn k(&self) -> usize {
        K
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<Kmer> {
        self.sorting.bucket_policy()
    }
}

fn merge(lhs: &mut KmerStat, rhs: &KmerStat) {
    lhs.set_count(lhs.count().wrapping_add(rhs.count()));
    lhs.total_qual *= rhs.total_qual;
    lhs.qual.add_qual_set(&rhs.qual);
}

struct KmerDataFiller<'a> {
    data: &'a KmerData,
    stats: Vec<Mutex<&'a mut [KmerStat]>>,
    shard_size: usize,
    probabilities: QualityProbabilities,
    threshold: i32,
}

impl<'a> KmerDataFiller<'a> {
    fn new(data: &'a KmerData, stats: &'a mut [KmerStat], threshold: i32) -> Self {
        let shard_size = stats.len().div_ceil(4096).max(1);
        Self {
            data,
            stats: stats.chunks_mut(shard_size).map(Mutex::new).collect(),
            shard_size,
            probabilities: QualityProbabilities::default(),
            threshold,
        }
    }

    fn push_kmer(&self, kmer: Kmer, quality: Option<&[u8]>, probability: f64) {
        let index = self.data.checking_seq_idx(kmer);
        if index != INVALID_IDX {
            let added = KmerStat::new(1, probability as f32, quality);
            let mut stats = self.stats[index / self.shard_size]
                .lock()
                .expect("Hammer statistics lock");
            merge(&mut stats[index % self.shard_size], &added);
        }
    }

    fn push_kmer_rc(&self, kmer: Kmer, quality: Option<&[u8]>, probability: f64) {
        let mut rc_quality = [0; K];
        let quality = if let Some(quality) = quality {
            for (dst, &src) in rc_quality.iter_mut().zip(quality.iter().rev()) {
                *dst = src;
            }
            Some(rc_quality.as_slice())
        } else {
            None
        };
        self.push_kmer(!kmer, quality, probability);
    }

    fn process(&self, read: &SingleRead) {
        let (mut generator, quality) = trimmed_generator(read, &self.probabilities, self.threshold);
        while generator.has_more() {
            let kmer = *generator.kmer();
            let start = generator.pos() - 1;
            let qualities = quality.map(|quality| &quality[start..start + K]);
            let probability = 1.0 - generator.correct_probability();
            self.push_kmer(kmer, qualities, probability);
            self.push_kmer_rc(kmer, qualities, probability);
            generator.advance();
        }
    }
}

struct KmerMultiplicityCounter {
    cqf: Cqf,
    overflow: AtomicBool,
}

impl KmerMultiplicityCounter {
    const SOLID_THRESHOLD: u64 = 2;
    const HEADROOM: f64 = 1.2;
    const DIGESTS_PER_BATCH: usize = 512;

    fn new(size: usize) -> io::Result<Self> {
        let capacity = ((size as f64 * Self::HEADROOM) as u64).saturating_add(1);
        Ok(Self {
            cqf: Cqf::new(capacity)?,
            overflow: AtomicBool::new(false),
        })
    }

    fn add_batch(&self, digests: &[u64]) {
        if !self.cqf.add_capped_batch(digests, Self::SOLID_THRESHOLD) {
            self.overflow.store(true, Ordering::Relaxed);
        }
    }

    fn process(&self, read: &SingleRead, probabilities: &QualityProbabilities, threshold: i32) {
        let (mut generator, _) = trimmed_generator(read, probabilities, threshold);
        let mut digests = [0; Self::DIGESTS_PER_BATCH];
        let mut len = 0;
        while generator.has_more() {
            let kmer = *generator.kmer();
            digests[len] = kmer.get_hash(0) as u64;
            digests[len + 1] = (!kmer).get_hash(0) as u64;
            len += 2;
            if len == digests.len() {
                self.add_batch(&digests);
                len = 0;
            }
            generator.advance();
        }
        if len != 0 {
            self.add_batch(&digests[..len]);
        }
    }

    fn overflowed(&self) -> bool {
        self.overflow.load(Ordering::Relaxed)
    }
}

struct KmerCountEstimator {
    hll: Vec<Hll<24>>,
}

impl KmerCountEstimator {
    fn new(threads: usize) -> Self {
        Self {
            hll: (0..threads).map(|_| Hll::new()).collect(),
        }
    }

    fn process(
        hll: &mut Hll<24>,
        read: &SingleRead,
        probabilities: &QualityProbabilities,
        threshold: i32,
    ) {
        let (mut generator, _) = trimmed_generator(read, probabilities, threshold);
        while generator.has_more() {
            let kmer = *generator.kmer();
            hll.add(kmer.get_hash(0) as u64);
            hll.add((!kmer).get_hash(0) as u64);
            generator.advance();
        }
    }

    fn upper_bound_cardinality(&self) -> f64 {
        self.hll[0].upper_bound_cardinality()
    }

    fn merge(&mut self) {
        let (first, rest) = self
            .hll
            .split_first_mut()
            .expect("Hammer k-mer counter workers");
        for hll in rest {
            first.merge(hll);
            hll.clear();
        }
    }
}

pub struct KmerDataCounter {
    num_files: usize,
}

impl KmerDataCounter {
    pub fn new(num_files: usize) -> Self {
        Self { num_files }
    }

    pub fn build_kmer_index(&self, data: &mut KmerData, config: &HammerConfig) -> io::Result<()> {
        let threads = config.general_max_nthreads.max(1) as usize;
        let filter = if config.count_filter_singletons {
            let probabilities = QualityProbabilities::default();
            let threshold = i32::from(config.input_trim_quality as u8);
            let expected = {
                let mut estimator = KmerCountEstimator::new(threads);
                for_each_read_batch(config, &mut estimator.hll, |hll, read| {
                    KmerCountEstimator::process(hll, read, &probabilities, threshold);
                })?;
                estimator.merge();
                estimator.upper_bound_cardinality() as usize
            };
            let counter = KmerMultiplicityCounter::new(expected)?;
            for_each_read_batch(config, &mut vec![(); threads], |_, read| {
                counter.process(read, &probabilities, threshold);
            })?;
            if counter.overflowed() {
                eprintln!(
                    "K-mer multiplicity filter is full (k-mer count was underestimated); singleton k-mer filtering is disabled for this run"
                );
                None
            } else {
                // The counting workers have joined. Share the completed filter
                // with the splitter's workers without locking each lookup.
                Some(counter.cqf.freeze())
            }
        } else {
            None
        };

        let splitter = HammerFilteringKmerSplitter::new(config, |kmer: &Kmer| {
            filter.as_ref().is_none_or(|filter| {
                filter.lookup(kmer.get_hash(0) as u64) >= KmerMultiplicityCounter::SOLID_THRESHOLD
            })
        })?;
        let storage = KmerDiskCounter::in_directory(&config.input_working_dir, splitter)?
            .count(self.num_files, threads)?;
        drop(filter);

        let mut index = HammerKmerIndex::new();
        KmerIndexBuilder::new(threads).build_index(&mut index, &storage)?;
        let count = storage.total_kmers()?;
        let needed = 1.25 * count as f64 * (size_of::<KmerStat>() + size_of::<Kmer>()) as f64;
        if needed > get_memory_limit()? as f64 {
            return Err(io::Error::new(
                io::ErrorKind::OutOfMemory,
                format!(
                    "The reads contain too many k-mers to fit into available memory. You need approx. {}GB of free RAM to assemble your dataset",
                    needed / 1024.0_f64.powi(3),
                ),
            ));
        }

        let mut kmers = Vec::new();
        kmers.try_reserve_exact(count).map_err(io::Error::other)?;
        kmers.resize(count, 0);
        let merge_threads = config
            .count_merge_nthreads
            .min(config.general_max_nthreads)
            .max(1) as usize;
        arrange_kmers(&mut kmers, &index, &storage, merge_threads)?;

        *data = KmerData {
            kmers,
            index,
            ..KmerData::new()
        };
        Ok(())
    }

    pub fn fill_kmer_data(&self, data: &mut KmerData, config: &HammerConfig) -> io::Result<()> {
        let threads = config.general_max_nthreads.max(1) as usize;
        let mut stats = Vec::new();
        stats
            .try_reserve_exact(data.kmers.len())
            .map_err(io::Error::other)?;
        stats.resize(data.kmers.len(), KmerStat::default());
        {
            let threshold = i32::from(config.input_trim_quality as u8);
            let filler = KmerDataFiller::new(data, &mut stats, threshold);
            for_each_read_batch(config, &mut vec![(); threads], |_, read| {
                filler.process(read)
            })?;
        }

        let mut singletons = 0;
        for stat in stats.iter_mut().chain(&mut data.push_back_buffer) {
            if stat.count() == 0 {
                return Err(invalid_data(
                    "indexed Hammer k-mer is absent from input reads",
                ));
            }
            stat.mark_bad();
            if stat.count() == 1 {
                singletons += 1;
            }
        }
        data.data = stats;
        let count = data.size();
        eprintln!(
            "There are {count} kmers in total. Among them {singletons} ({:.6}%) are singletons.",
            100.0 * singletons as f64 / count as f64,
        );
        Ok(())
    }
}

fn arrange_kmers(
    sequence: &mut [u64],
    index: &HammerKmerIndex,
    storage: &KmerDiskStorage<Kmer>,
    threads: usize,
) -> io::Result<()> {
    let buckets = storage.num_buckets();
    let buckets_per_worker = buckets.div_ceil(threads).max(1);
    let mut offsets = vec![0_usize; buckets + 1];
    for bucket in 0..buckets {
        offsets[bucket + 1] = offsets[bucket] + storage.bucket_size(bucket)?;
    }
    let offsets = &offsets;
    thread::scope(move |scope| {
        let mut sequence = sequence;
        let mut workers = Vec::new();
        for start in (0..buckets).step_by(buckets_per_worker) {
            let end = (start + buckets_per_worker).min(buckets);
            let (output, remaining) =
                std::mem::take(&mut sequence).split_at_mut(offsets[end] - offsets[start]);
            sequence = remaining;
            workers.push(scope.spawn(move || {
                for bucket in start..end {
                    let mut entries = storage.bucket(bucket)?;
                    while let Some(record) = entries.next_record()? {
                        let position = index.raw_seq_idx(record);
                        if !(offsets[bucket]..offsets[bucket + 1]).contains(&position) {
                            return Err(invalid_data(
                                "Hammer perfect hash index returned an invalid position",
                            ));
                        }
                        output[position - offsets[start]] = record[0];
                    }
                }
                Ok(())
            }));
        }
        for worker in workers {
            worker
                .join()
                .expect("Hammer k-mer arrangement worker panicked")?;
        }
        Ok(())
    })
}
