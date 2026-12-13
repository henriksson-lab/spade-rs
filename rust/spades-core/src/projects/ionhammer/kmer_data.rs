// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::cmp::Ordering;
use std::collections::VecDeque;
use std::io::{self, Read, Write};
use std::ops::{Index, IndexMut};
use std::sync::Mutex;

use bytemuck::cast_slice;

use crate::common::io::{
    binary::NativeValue,
    reads::{
        file_read_flags::{FileReadFlags, OffsetType},
        file_reader::FileReadStream,
        read_processor::ReadProcessor,
        read_stream::ReadStreamSource,
        single_read::SingleRead,
    },
};
use crate::common::kmer_index::kmer_mph::{
    boophf::Boophf,
    kmer_buckets::KmerSegmentPolicy,
    kmer_index::{INVALID_IDX, KmerIndex},
    kmer_index_builder::{KmerDiskCounter, KmerIndexBuilder},
    kmer_splitter::{KmerBufferLane, KmerSortingSplitter, KmerSplitter, RawKmers},
};

use super::config_struct::HammerConfig;
use super::h_seq::HomopolymerRun;
use super::hkmer::{HKmer, K};
use super::valid_hkmer_generator::ValidHKmerGenerator;

#[derive(Clone, Copy, Debug)]
pub struct KmerStat {
    pub count: i32,
    pub kmer: HKmer,
    pub qual: f32,
    pub posterior_genomic_ll: f32,
    pub dist_one_subcluster: bool,
}

impl KmerStat {
    pub fn new(count: i32, kmer: HKmer, qual: f32) -> Self {
        Self {
            count,
            kmer,
            qual,
            posterior_genomic_ll: -10000.0,
            dist_one_subcluster: false,
        }
    }

    pub fn good(&self, config: &HammerConfig) -> bool {
        f64::from(self.posterior_genomic_ll) > Self::good_threshold(config)
    }

    pub fn good_threshold(config: &HammerConfig) -> f64 {
        config.good_threshold
    }

    pub fn skip(&self, config: &HammerConfig) -> bool {
        f64::from(self.posterior_genomic_ll) > config.skip_threshold && !self.dist_one_subcluster
    }
}

impl Default for KmerStat {
    fn default() -> Self {
        Self::new(0, HKmer::default(), 0.0)
    }
}

pub type HammerKmerIndex = KmerIndex<HKmer, Boophf>;

#[derive(Default)]
pub struct KmerData {
    data: Vec<KmerStat>,
    push_back_buffer: Vec<KmerStat>,
    index: HammerKmerIndex,
}

impl KmerData {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn capacity(&self) -> usize {
        self.data.capacity()
    }

    pub fn clear(&mut self) {
        self.data = Vec::new();
        self.push_back_buffer = Vec::new();
    }

    pub fn push_back(&mut self, stat: KmerStat) -> usize {
        self.push_back_buffer.push(stat);
        self.data.len() + self.push_back_buffer.len() - 1
    }

    pub fn seq_idx(&self, sequence: &HKmer) -> usize {
        self.index.seq_idx(sequence)
    }

    pub fn checking_seq_idx(&self, sequence: &HKmer) -> usize {
        let index = self.seq_idx(sequence);
        if index < self.size() && *sequence == self[index].kmer {
            index
        } else {
            INVALID_IDX
        }
    }

    pub fn binary_write(&self, output: &mut impl Write) -> io::Result<()> {
        self.data.len().write_raw(output)?;
        for stat in &self.data {
            stat.count.write_raw(output)?;
            output.write_all(cast_slice(stat.kmer.data()))?;
            stat.qual.write_raw(output)?;
            stat.posterior_genomic_ll.write_raw(output)?;
            // Native entries end with a bool, the released lock byte and two padding bytes.
            output.write_all(&[u8::from(stat.dist_one_subcluster), 0, 0, 0])?;
        }
        self.index.serialize(output)
    }

    pub fn binary_read(&mut self, input: &mut impl Read) -> io::Result<()> {
        let size = usize::read_raw(input)?;
        let mut data = Vec::new();
        data.try_reserve_exact(size).map_err(io::Error::other)?;
        let mut raw = [0; K];
        let mut trailer = [0; 4];
        for _ in 0..size {
            let count = i32::read_raw(input)?;
            input.read_exact(&mut raw)?;
            let kmer = HKmer::new(raw.iter().copied().map(HomopolymerRun::from_raw));
            let qual = f32::read_raw(input)?;
            let posterior_genomic_ll = f32::read_raw(input)?;
            input.read_exact(&mut trailer)?;
            data.push(KmerStat {
                count,
                kmer,
                qual,
                posterior_genomic_ll,
                dist_one_subcluster: trailer[0] != 0,
            });
        }
        let mut index = HammerKmerIndex::new();
        index.deserialize(input)?;
        if data.len() != index.size() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "IonHammer k-mer checkpoint record count differs from index size",
            ));
        }
        self.data = data;
        self.index = index;
        Ok(())
    }
}

impl Index<usize> for KmerData {
    type Output = KmerStat;

    fn index(&self, index: usize) -> &Self::Output {
        if let Some(stat) = self.data.get(index) {
            stat
        } else {
            &self.push_back_buffer[index - self.data.len()]
        }
    }
}

impl IndexMut<usize> for KmerData {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        let size = self.data.len();
        if index < size {
            &mut self.data[index]
        } else {
            &mut self.push_back_buffer[index - size]
        }
    }
}

impl Index<&HKmer> for KmerData {
    type Output = KmerStat;

    fn index(&self, sequence: &HKmer) -> &Self::Output {
        &self[self.seq_idx(sequence)]
    }
}

impl IndexMut<&HKmer> for KmerData {
    fn index_mut(&mut self, sequence: &HKmer) -> &mut Self::Output {
        let index = self.seq_idx(sequence);
        &mut self[index]
    }
}

pub struct CountCmp<'a> {
    kmer_data: &'a KmerData,
}

impl<'a> CountCmp<'a> {
    pub fn new(kmer_data: &'a KmerData) -> Self {
        Self { kmer_data }
    }

    pub fn compare(&self, lhs: usize, rhs: usize) -> Ordering {
        let left = &self.kmer_data[lhs];
        let right = &self.kmer_data[rhs];
        right
            .count
            .cmp(&left.count)
            .then_with(|| left.kmer.size().cmp(&right.kmer.size()))
    }
}

type KmerGenerator<'a> = ValidHKmerGenerator<'a, K>;

const READS_PER_LANE: usize = 512;

struct BufferFiller {
    processed: usize,
}

impl BufferFiller {
    fn new() -> Self {
        Self { processed: 0 }
    }

    fn processed(&self) -> usize {
        self.processed
    }

    fn process(read: &SingleRead, lane: &mut KmerBufferLane<'_, HKmer>) -> bool {
        let mut generator =
            KmerGenerator::from_read(read, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        let mut stop = false;
        while generator.has_more() {
            let sequence = *generator.kmer();
            stop |= lane.push_sequence(&sequence);
            stop |= lane.push_sequence(&!sequence);
            generator.next();
        }
        stop
    }
}

struct HammerKmerSplitter<'a> {
    sorting: KmerSortingSplitter<HKmer>,
    config: &'a HammerConfig,
}

impl<'a> HammerKmerSplitter<'a> {
    fn new(config: &'a HammerConfig) -> io::Result<Self> {
        Ok(Self {
            sorting: KmerSortingSplitter::from_path(&config.working_dir, K)?,
            config,
        })
    }
}

impl KmerSplitter<HKmer> for HammerKmerSplitter<'_> {
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        let out =
            self.sorting
                .prepare_buffers(num_files, nthreads, self.config.count_split_buffer)?;
        let mut reads: Vec<VecDeque<SingleRead>> = (0..nthreads).map(|_| VecDeque::new()).collect();
        let mut filler = BufferFiller::new();
        let mut progress = 15;
        for path in self.config.dataset.reads() {
            let mut reader = FileReadStream::new(path, ion_read_flags())?;
            while !reader.eof() || reads.iter().any(|lane| !lane.is_empty()) {
                for lane in &mut reads {
                    while lane.len() < READS_PER_LANE && !reader.eof() {
                        let mut read = SingleRead::default();
                        reader.read(&mut read)?;
                        if !read.get_sequence_string().is_empty()
                            && read.get_quality_string().is_empty()
                        {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("IonHammer input {} lacks quality scores", path.display()),
                            ));
                        }
                        lane.push_back(read);
                    }
                }
                filler.processed += self.sorting.for_each_lane(&mut reads, |lane, reads| {
                    let mut processed = 0;
                    while let Some(read) = reads.pop_front() {
                        processed += 1;
                        if BufferFiller::process(&read, lane) {
                            break;
                        }
                    }
                    Ok(processed)
                })?;
                self.sorting.dump_buffers(&out)?;
                if filler.processed() >> progress != 0 {
                    eprintln!("Processed {} reads", filler.processed());
                    progress += 1;
                }
            }
        }
        eprintln!("Processed {} reads", filler.processed());
        self.sorting.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.sorting.kmer_size()
    }

    fn k(&self) -> usize {
        K
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<HKmer> {
        self.sorting.bucket_policy()
    }
}

pub(super) fn ion_read_flags() -> FileReadFlags {
    FileReadFlags::new(OffsetType::PhredOffset, true, true, true, false)
}

fn merge(lhs: &mut KmerStat, rhs: KmerStat) {
    if lhs.count == 0 {
        lhs.kmer = rhs.kmer;
    }
    lhs.count = lhs.count.wrapping_add(rhs.count);
    lhs.qual += rhs.qual;
}

struct KmerDataFiller<'a> {
    index: &'a HammerKmerIndex,
    stats: Vec<Mutex<&'a mut [KmerStat]>>,
    shard_size: usize,
    random_state: Mutex<u64>,
    sample_rate: f64,
}

impl<'a> KmerDataFiller<'a> {
    fn new(index: &'a HammerKmerIndex, data: &'a mut [KmerStat], sample_rate: f64) -> Self {
        let shard_size = data.len().div_ceil(4096).max(1);
        Self {
            index,
            stats: data.chunks_mut(shard_size).map(Mutex::new).collect(),
            shard_size,
            random_state: Mutex::new(42),
            sample_rate,
        }
    }

    fn next_uniform(&self) -> f64 {
        // libstdc++ default_random_engine and its canonical double distribution.
        const MODULUS: u64 = 2_147_483_647;
        const RANGE: f64 = (MODULUS - 1) as f64;
        let mut state = self.random_state.lock().expect("IonHammer random engine");
        *state = (*state * 16807) % MODULUS;
        let low = (*state - 1) as f64;
        *state = (*state * 16807) % MODULUS;
        let high = (*state - 1) as f64;
        let uniform = (low + high * RANGE) / (RANGE * RANGE);
        uniform.min(f64::from_bits(1.0_f64.to_bits() - 1))
    }

    fn push_kmer(&self, kmer: HKmer, qual: f64) {
        let index = self.index.seq_idx(&kmer);
        let mut stats = self.stats[index / self.shard_size]
            .lock()
            .expect("IonHammer k-mer statistics");
        merge(
            &mut stats[index % self.shard_size],
            KmerStat::new(1, kmer, qual as f32),
        );
    }

    fn push_kmer_rc(&self, kmer: HKmer, qual: f64) {
        self.push_kmer(!kmer, qual);
    }

    fn process(&self, read: SingleRead) -> bool {
        let mut generator =
            KmerGenerator::from_read(&read, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        if self.sample_rate < 1.0 && self.next_uniform() > self.sample_rate {
            return false;
        }

        let mut prior = 1.0;
        while generator.has_more() {
            let kmer = *generator.kmer();
            let probability = generator.correct_probability();
            generator.next();

            debug_assert!((0.0..1.0).contains(&probability));
            let correct = probability * prior;
            prior *= 0.9999;
            let quality = (1.0 - correct).ln();
            self.push_kmer(kmer, quality);
            self.push_kmer_rc(kmer, quality);
        }
        false
    }
}

pub struct KmerDataCounter {
    num_files: usize,
}

impl KmerDataCounter {
    pub fn new(num_files: usize) -> Self {
        Self { num_files }
    }

    pub fn fill_kmer_data(&self, data: &mut KmerData, config: &HammerConfig) -> io::Result<()> {
        let threads = config.max_nthreads as usize;
        let splitter = HammerKmerSplitter::new(config)?;
        let mut counter = KmerDiskCounter::in_directory(&config.working_dir, splitter)?;
        let mut index = HammerKmerIndex::new();
        let storage = KmerIndexBuilder::with_buckets(self.num_files, threads)
            .build_index_from_counter(&mut index, &mut counter, false)?;

        let size = storage.total_kmers()?;
        let mut stats = Vec::new();
        stats.try_reserve_exact(size).map_err(io::Error::other)?;
        stats.resize(size, KmerStat::default());
        for path in config.dataset.reads() {
            let mut reader = FileReadStream::new(path, ion_read_flags())?;
            let filler = KmerDataFiller::new(&index, &mut stats, config.sample_rate);
            ReadProcessor::new(threads).run(&mut reader, |read| filler.process(read))?;
        }

        let singletons = stats.iter().filter(|stat| stat.count == 1).count();
        let skipped = stats.iter().filter(|stat| stat.count == 0).count();
        eprintln!(
            "Collected {size} k-mers, including {singletons} singletons and {skipped} skipped"
        );
        data.data = stats;
        data.index = index;
        Ok(())
    }
}
