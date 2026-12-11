// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::marker::PhantomData;
use std::ops::{Deref, DerefMut};

use crate::common::adt::lemiere_mod_reduce::multiply_high_u64;
use crate::common::io::binary::{bin_read_into, bin_write};
use crate::common::sequence::rtseq::RuntimeSeq;
use crate::common::sequence::seq::{Seq, SeqWord};
use crate::common::sequence::simple_seq::SimpleSeq;

/// Seeded hash operations used for packed k-mers and their raw records.
pub trait HashKmer {
    type Word: SeqWord;

    fn hash(&self, seed: u64) -> usize;
    fn hash_data(data: &[Self::Word], seed: u64) -> usize;
}

impl<const N: usize, const WORDS: usize, T: SeqWord> HashKmer for Seq<N, WORDS, T> {
    type Word = T;

    fn hash(&self, seed: u64) -> usize {
        self.get_hash(seed)
    }

    fn hash_data(data: &[T], seed: u64) -> usize {
        Self::get_hash_data(data, seed)
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> HashKmer for RuntimeSeq<MAX_N, WORDS, T> {
    type Word = T;

    fn hash(&self, seed: u64) -> usize {
        self.get_hash(seed)
    }

    fn hash_data(data: &[T], seed: u64) -> usize {
        Self::get_hash_data(data, seed)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> HashKmer for SimpleSeq<N, WORDS, T> {
    type Word = T;

    fn hash(&self, seed: u64) -> usize {
        self.get_hash(seed as u32)
    }

    fn hash_data(data: &[T], seed: u64) -> usize {
        Self::get_hash_data(data, seed as u32)
    }
}

#[derive(Clone, Copy, Default)]
pub struct KmerSegmentPolicyBase {
    num_segments: usize,
}

impl KmerSegmentPolicyBase {
    pub const fn new(num_segments: usize) -> Self {
        Self { num_segments }
    }

    pub fn reset(&mut self, num_segments: usize) {
        self.num_segments = num_segments;
    }

    pub const fn num_segments(&self) -> usize {
        self.num_segments
    }

    pub fn bin_read(&mut self, stream: &mut impl Read) -> io::Result<()> {
        bin_read_into(stream, &mut self.num_segments)
    }

    pub fn bin_write(&self, stream: &mut impl Write) -> io::Result<()> {
        bin_write(stream, &self.num_segments)
    }

    fn reduce(&self, val: u64) -> u64 {
        multiply_high_u64(val, self.num_segments as u64)
    }
}

pub struct KmerSegmentPolicy<K> {
    base: KmerSegmentPolicyBase,
    kmer: PhantomData<fn() -> K>,
}

impl<K> KmerSegmentPolicy<K> {
    pub const fn new(num_segments: usize) -> Self {
        Self {
            base: KmerSegmentPolicyBase::new(num_segments),
            kmer: PhantomData,
        }
    }
}

impl<K: HashKmer> KmerSegmentPolicy<K> {
    /// Matches C++ KMerSegmentPolicy::operator()(const Seq&) const.
    pub fn segment(&self, s: &K) -> usize {
        if self.num_segments() == 1 {
            return 0;
        }
        self.base.reduce(s.hash(0) as u64) as usize
    }

    /// Matches the C++ raw-record overload of KMerSegmentPolicy::operator().
    pub fn segment_raw(&self, s: &[K::Word]) -> usize {
        if self.num_segments() == 1 {
            return 0;
        }
        self.base.reduce(K::hash_data(s, 0) as u64) as usize
    }
}

impl<K> Default for KmerSegmentPolicy<K> {
    fn default() -> Self {
        Self::new(0)
    }
}

impl<K> Deref for KmerSegmentPolicy<K> {
    type Target = KmerSegmentPolicyBase;

    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl<K> DerefMut for KmerSegmentPolicy<K> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}
