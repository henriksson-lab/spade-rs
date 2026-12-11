// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::{File, remove_file};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::thread;

use bytemuck::{cast_slice, cast_slice_mut};

use crate::common::adt::concurrent_dsu::ConcurrentDsu;
use crate::common::io::binary::NativeValue;
use crate::common::sequence::seq::Seq;

use super::config_struct_hammer::HammerConfig;
use super::hammer_tools::initialize_sub_kmer_positions;
use super::kmer_data::KmerData;
use super::kmer_stat::{K, Kmer, hamdist_kmer};
use super::parallel_radix_sort::{PairSort, RadixKey};

pub type SubKmer = Seq<{ K.div_ceil(2) }, 1, u32>;

pub fn binary_read(input: &mut impl Read) -> io::Result<SubKmer> {
    let word = u32::read_raw(input)?;
    Ok(SubKmer::from_const_data(K.div_ceil(2) as u32, &[word]))
}

pub fn binary_write(output: &mut impl Write, kmer: &SubKmer) -> io::Result<()> {
    kmer.data()[0].write_raw(output)
}

pub trait SubKmerSerializer {
    fn serialize(&self, kmer: Kmer) -> SubKmer;
}

pub struct SubKmerPartSerializer {
    from: usize,
    to: usize,
}

impl SubKmerPartSerializer {
    pub fn new(from: usize, to: usize) -> Self {
        assert!(from <= to && to <= K && to - from <= K.div_ceil(2));
        Self { from, to }
    }
}

impl SubKmerSerializer for SubKmerPartSerializer {
    fn serialize(&self, kmer: Kmer) -> SubKmer {
        let mut result = SubKmer::new();
        for (index, position) in (self.from..self.to).enumerate() {
            result.set(index, kmer.get(position));
        }
        result
    }
}

pub struct SubKmerStridedSerializer {
    from: usize,
    stride: usize,
}

impl SubKmerStridedSerializer {
    pub fn new(from: usize, stride: usize) -> Self {
        assert!(stride != 0 && from + stride <= K);
        Self { from, stride }
    }
}

impl SubKmerSerializer for SubKmerStridedSerializer {
    fn serialize(&self, kmer: Kmer) -> SubKmer {
        let mut result = SubKmer::new();
        for (index, position) in (self.from..K).step_by(self.stride).enumerate() {
            result.set(index, kmer.get(position));
        }
        result
    }
}

pub fn serialize(
    blocks: &mut impl Write,
    kmers: &mut impl Write,
    data: &KmerData,
    block: Option<&[usize]>,
    serializer: &impl SubKmerSerializer,
) -> io::Result<()> {
    let count = block.map_or(data.size(), <[usize]>::len);
    count.write_raw(blocks)?;
    if let Some(block) = block {
        blocks.write_all(cast_slice(block))?;
    } else {
        for index in 0..count {
            index.write_raw(blocks)?;
        }
    }
    for i in 0..count {
        let index = block.map_or(i, |block| block[i]);
        binary_write(kmers, &serializer.serialize(data.kmer(index)))?;
    }
    Ok(())
}

pub struct EncoderKmer;

impl EncoderKmer {
    pub fn extract(kmer: &SubKmer, shift: usize, base: usize) -> usize {
        kmer.data()[0].digit(shift, base)
    }
}

pub struct SubKmerComparator;

impl SubKmerComparator {
    pub fn less(&self, lhs: &SubKmer, rhs: &SubKmer) -> bool {
        lhs.data() < rhs.data()
    }
}

pub struct SubKmerSplitter {
    blocks_path: PathBuf,
    kmers_path: PathBuf,
}

impl SubKmerSplitter {
    pub fn new(blocks_path: PathBuf, kmers_path: PathBuf) -> Self {
        Self {
            blocks_path,
            kmers_path,
        }
    }

    pub fn serialize(output: &mut impl Write, block: &[usize]) -> io::Result<()> {
        block.len().write_raw(output)?;
        output.write_all(cast_slice(block))
    }

    pub fn deserialize(
        blocks: &mut Vec<usize>,
        kmers: &mut Vec<SubKmer>,
        blocks_input: &mut impl Read,
        kmers_input: &mut impl Read,
    ) -> io::Result<()> {
        let count = usize::read_raw(blocks_input)?;
        blocks.clear();
        blocks.try_reserve_exact(count).map_err(io::Error::other)?;
        blocks.resize(count, 0);
        blocks_input.read_exact(cast_slice_mut(blocks))?;
        kmers.clear();
        kmers.try_reserve_exact(count).map_err(io::Error::other)?;
        for _ in 0..count {
            kmers.push(binary_read(kmers_input)?);
        }
        Ok(())
    }

    pub fn split(
        &self,
        threads: usize,
        mut operation: impl FnMut(&[usize]) -> io::Result<()>,
    ) -> io::Result<(usize, usize)> {
        let mut blocks_input = BufReader::new(File::open(&self.blocks_path)?);
        let mut kmers_input = BufReader::new(File::open(&self.kmers_path)?);
        // File handles keep the working data alive after unlinking.
        remove_file(&self.blocks_path)?;
        remove_file(&self.kmers_path)?;

        let mut blocks = Vec::new();
        let mut kmers = Vec::new();
        let mut sorter = PairSort::new(0);
        let mut input_count = 0;
        let mut output_count = 0;
        while !blocks_input.fill_buf()?.is_empty() {
            Self::deserialize(&mut blocks, &mut kmers, &mut blocks_input, &mut kmers_input)?;
            let sort_threads = if kmers.len() > 16_000 { threads } else { 1 };
            sorter.sort_with(
                &mut kmers,
                &mut blocks,
                u32::BITS as usize,
                8,
                sort_threads,
                EncoderKmer::extract,
            );
            let mut start = 0;
            while start < kmers.len() {
                let key = &kmers[start];
                let end = start
                    + 1
                    + kmers[start + 1..]
                        .partition_point(|other| !SubKmerComparator.less(key, other));
                operation(&blocks[start..end])?;
                output_count += 1;
                start = end;
            }
            input_count += 1;
        }
        Ok((input_count, output_count))
    }
}

fn can_merge(uf: &ConcurrentDsu, first: usize, second: usize) -> bool {
    const HARD_THRESHOLD: usize = 2500;
    let first = uf.set_size(first);
    let second = uf.set_size(second);
    first + second <= HARD_THRESHOLD
        && (first <= HARD_THRESHOLD * 3 / 4 || second <= 50)
        && (second <= HARD_THRESHOLD * 3 / 4 || first <= 50)
}

fn process_block_quadratic(uf: &ConcurrentDsu, block: &[usize], data: &KmerData, tau: u32) {
    for (i, &first) in block.iter().enumerate() {
        let kmer = data.kmer(first);
        for &second in &block[i + 1..] {
            if !uf.same(first, second)
                && can_merge(uf, first, second)
                && hamdist_kmer(&kmer, &data.kmer(second), tau) <= tau
            {
                uf.unite(first, second);
            }
        }
    }
}

fn work_paths(prefix: &Path, pass: &str) -> (PathBuf, PathBuf) {
    let prefix = crate::common::io::append_suffix(prefix, pass);
    (
        crate::common::io::append_suffix(&prefix, ".blocks"),
        crate::common::io::append_suffix(&prefix, ".kmers"),
    )
}

pub struct KmerHamClusterer {
    tau: u32,
}

impl KmerHamClusterer {
    pub fn new(tau: u32) -> Self {
        Self { tau }
    }

    pub fn cluster(
        &self,
        prefix: &Path,
        data: &KmerData,
        uf: &ConcurrentDsu,
        config: &HammerConfig,
    ) -> io::Result<()> {
        let parts = self.tau as usize + 1;
        if !(2..=K.div_ceil(2)).contains(&parts) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Hamming threshold is outside the sub-k-mer partition range",
            ));
        }
        let threads = config.general_max_nthreads.max(1) as usize;
        let (first_blocks, first_kmers) = work_paths(prefix, ".first");
        {
            let mut blocks = BufWriter::new(File::create(&first_blocks)?);
            let mut kmers = BufWriter::new(File::create(&first_kmers)?);
            let positions = initialize_sub_kmer_positions(self.tau);
            for bounds in positions.windows(2) {
                let serializer = SubKmerPartSerializer::new(bounds[0], bounds[1]);
                serialize(&mut blocks, &mut kmers, data, None, &serializer)?;
            }
            blocks.flush()?;
            kmers.flush()?;
        }

        let (second_blocks, second_kmers) = work_paths(prefix, ".second");
        let mut big_blocks = 0;
        {
            let mut blocks = BufWriter::new(File::create(&second_blocks)?);
            let mut kmers = BufWriter::new(File::create(&second_kmers)?);
            let splitter = SubKmerSplitter::new(first_blocks, first_kmers);
            let threshold = config.hamming_blocksize_quadratic_threshold as usize;
            let (inputs, outputs) = splitter.split(threads, |block| {
                if block.len() < threshold {
                    process_block_quadratic(uf, block, data, self.tau);
                } else {
                    big_blocks += 1;
                    for part in 0..parts {
                        let serializer = SubKmerStridedSerializer::new(part, parts);
                        serialize(&mut blocks, &mut kmers, data, Some(block), &serializer)?;
                    }
                }
                Ok(())
            })?;
            assert_eq!(inputs, parts);
            assert!(outputs <= parts * data.size());
            blocks.flush()?;
            kmers.flush()?;
        }

        let splitter = SubKmerSplitter::new(second_blocks, second_kmers);
        let (inputs, outputs) = splitter.split(threads, |block| {
            process_block_quadratic(uf, block, data, self.tau);
            Ok(())
        })?;
        assert_eq!(inputs, parts * big_blocks);
        assert!(outputs <= parts * parts * data.size());
        Ok(())
    }
}

const FULLY_LOCKED: u64 = 3;

fn can_merge2(uf: &ConcurrentDsu, kmer: usize, candidate: usize) -> bool {
    uf.root_aux(kmer) != FULLY_LOCKED && uf.root_aux(candidate) != FULLY_LOCKED
}

fn cluster_chunk(start: usize, end: usize, data: &KmerData, uf: &ConcurrentDsu, threads: usize) {
    let width = (end - start).div_ceil(threads).max(1);
    thread::scope(|scope| {
        for start in (start..end).step_by(width) {
            scope.spawn(move || {
                for index in start..(start + width).min(end) {
                    let kmer = data.kmer(index);
                    let reverse = !kmer;
                    if kmer.get_hash(0) > reverse.get_hash(0) {
                        continue;
                    }
                    let kmer_index = data.seq_idx(kmer);
                    let mut reverse_index = None;
                    for position in 0..K {
                        let mut candidate = kmer;
                        let base = kmer.get(position);
                        for replacement in 0..4 {
                            if replacement == base {
                                continue;
                            }
                            candidate.set(position, replacement);
                            let candidate_index = data.checking_seq_idx(candidate);
                            if candidate_index != usize::MAX
                                && can_merge2(uf, kmer_index, candidate_index)
                            {
                                uf.unite(kmer_index, candidate_index);
                                let rc_candidate_index = data.seq_idx(!candidate);
                                let rc_index =
                                    *reverse_index.get_or_insert_with(|| data.seq_idx(reverse));
                                uf.unite(rc_index, rc_candidate_index);
                            }
                        }
                    }
                }
            });
        }
    });
    thread::scope(|scope| {
        for start in (start..end).step_by(width) {
            scope.spawn(move || {
                for index in start..(start + width).min(end) {
                    if uf.set_size(index) >= 2500 && uf.root_aux(index) != FULLY_LOCKED {
                        uf.set_root_aux(index, FULLY_LOCKED);
                    }
                }
            });
        }
    });
}

#[derive(Default)]
pub struct TauOneKmerHamClusterer;

impl TauOneKmerHamClusterer {
    pub fn new() -> Self {
        Self
    }

    pub fn cluster(
        &self,
        _prefix: &Path,
        data: &KmerData,
        uf: &ConcurrentDsu,
        config: &HammerConfig,
    ) -> io::Result<()> {
        const CHUNK_SIZE: usize = 64 * 1024;
        let threads = config.general_max_nthreads.max(1) as usize;
        for start in (0..data.size()).step_by(CHUNK_SIZE) {
            let end = (start + CHUNK_SIZE).min(data.size());
            cluster_chunk(start, end, data, uf, threads);
        }
        Ok(())
    }
}
