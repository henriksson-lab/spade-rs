// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::mem;

use bytemuck::{cast_slice, cast_slice_mut};
use xxhash_rust::xxh3::xxh3_128;

use super::kmer_buckets::KmerSegmentPolicy;
use super::kmer_index_traits::RawKmer;
use crate::common::io::binary::NativeValue;
use crate::common::kmer_index::ph_map::key_with_hash::SequenceIndex;

pub const INVALID_IDX: usize = usize::MAX;

/// Operations provided upstream by the vendored BooPHF index.
///
/// The backend owns the perfect hash implementation and the wire format of
/// each segment. Hash pairs carry the high word first, as in the upstream API.
pub trait MphfBackend: Sized {
    fn lookup(&self, hash: (u64, u64)) -> u64;
    fn size(&self) -> usize;
    fn mem_size(&self) -> usize;
    fn save(&self, writer: &mut impl Write) -> io::Result<()>;
    fn load(reader: &mut impl Read) -> io::Result<Self>;
}

struct HashFunction128;

impl HashFunction128 {
    fn hash<K: RawKmer>(k: &K) -> (u64, u64) {
        Self::hash_raw::<K>(k.raw_words())
    }

    fn hash_raw<K: RawKmer>(k: &[K::Word]) -> (u64, u64) {
        Self::hash_bytes(cast_slice(k))
    }

    fn hash_bytes(bytes: &[u8]) -> (u64, u64) {
        let hash = xxh3_128(bytes);
        ((hash >> 64) as u64, hash as u64)
    }
}

/// A segmented perfect hash index over packed k-mers.
pub struct KmerIndex<K, M> {
    index: Vec<M>,
    segment_starts: Vec<usize>,
    size: usize,
    segment_policy: KmerSegmentPolicy<K>,
}

impl<K, M> KmerIndex<K, M> {
    pub fn new() -> Self {
        Self {
            index: Vec::new(),
            segment_starts: Vec::new(),
            size: 0,
            segment_policy: KmerSegmentPolicy::new(0),
        }
    }

    pub fn clear(&mut self) {
        self.segment_starts.clear();
        self.index.clear();
        self.size = 0;
        self.segment_policy.reset(0);
    }

    pub const fn size(&self) -> usize {
        self.size
    }

    pub fn swap(&mut self, other: &mut Self) {
        mem::swap(self, other);
    }
}

impl<K, M: MphfBackend> KmerIndex<K, M> {
    /// Installs the segments and offsets produced by an index builder.
    pub fn from_segments(index: Vec<M>, segment_starts: Vec<usize>) -> io::Result<Self> {
        if segment_starts.len() != index.len() + 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected one offset per k-mer index segment and a terminal entry",
            ));
        }
        let segment_policy = KmerSegmentPolicy::new(index.len());
        let mut result = Self {
            index,
            segment_starts,
            size: 0,
            segment_policy,
        };
        result.count_size();
        Ok(result)
    }

    pub fn mem_size(&self) -> usize {
        self.index.iter().map(M::mem_size).sum()
    }

    pub fn count_size(&mut self) {
        self.size = self.index.iter().map(M::size).sum();
    }

    pub fn serialize(&self, writer: &mut impl Write) -> io::Result<()> {
        let num_segments = self.index.len();
        num_segments.write_raw(writer)?;
        for segment in &self.index {
            segment.save(writer)?;
        }
        if self.segment_starts.is_empty() {
            return 0_usize.write_raw(writer);
        }
        writer.write_all(cast_slice(&self.segment_starts))
    }

    pub fn deserialize(&mut self, reader: &mut impl Read) -> io::Result<()> {
        let num_segments = usize::read_raw(reader)?;
        let num_offsets = num_segments.checked_add(1).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "k-mer index offset count overflow",
            )
        })?;
        let mut index = Vec::new();
        index
            .try_reserve_exact(num_segments)
            .map_err(io::Error::other)?;
        for _ in 0..num_segments {
            index.push(M::load(reader)?);
        }

        let mut segment_starts = Vec::new();
        segment_starts
            .try_reserve_exact(num_offsets)
            .map_err(io::Error::other)?;
        segment_starts.resize(num_offsets, 0);
        reader.read_exact(cast_slice_mut(&mut segment_starts))?;
        *self = Self::from_segments(index, segment_starts)?;
        Ok(())
    }
}

impl<K: RawKmer, M: MphfBackend> KmerIndex<K, M> {
    pub fn seq_idx(&self, s: &K) -> usize {
        self.segment_idx(self.seq_bucket(s), HashFunction128::hash(s))
    }

    pub fn raw_seq_idx(&self, data: &[K::Word]) -> usize {
        self.segment_idx(
            self.raw_seq_bucket(data),
            HashFunction128::hash_raw::<K>(data),
        )
    }

    fn seq_bucket(&self, s: &K) -> usize {
        self.segment_policy.segment(s)
    }

    fn raw_seq_bucket(&self, data: &[K::Word]) -> usize {
        self.segment_policy.segment_raw(data)
    }

    fn segment_idx(&self, bucket: usize, hash: (u64, u64)) -> usize {
        let Some(segment) = self.index.get(bucket) else {
            return INVALID_IDX;
        };
        let idx = segment.lookup(hash);
        if idx == u64::MAX {
            INVALID_IDX
        } else {
            self.segment_starts[bucket] + idx as usize
        }
    }
}

impl<K, M> Default for KmerIndex<K, M> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: RawKmer, M: MphfBackend> SequenceIndex<K> for KmerIndex<K, M> {
    fn seq_idx(&self, key: &K) -> usize {
        KmerIndex::seq_idx(self, key)
    }
}
