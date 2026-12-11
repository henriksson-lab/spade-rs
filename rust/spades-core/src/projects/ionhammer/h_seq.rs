// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;
use std::hash::{Hash, Hasher};
use std::ops::{Index, IndexMut, Not, Shl, ShlAssign, Shr};

use bytemuck::{Pod, Zeroable, cast_slice};
use xxhash_rust::xxh3::xxh3_64_with_seed;

use crate::common::adt::kmer_vector::PackedKmer;
use crate::common::io::kmers::kmer_iterator::RawKmerWord;
use crate::common::kmer_index::kmer_mph::{kmer_buckets::HashKmer, kmer_index_traits::RawKmer};
use crate::common::sequence::nucl::{complement, dignucl, is_nucl, nucl};

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct HomopolymerRun(u8);

// SAFETY: The transparent byte representation has no padding or invalid bits.
unsafe impl Zeroable for HomopolymerRun {}
unsafe impl Pod for HomopolymerRun {}

impl HomopolymerRun {
    pub const fn new(nucleotide: u8, len: u8) -> Self {
        Self(((nucleotide & 3) << 6) | (len & 63))
    }

    pub const fn from_raw(raw: u8) -> Self {
        Self(raw)
    }

    pub const fn raw(self) -> u8 {
        self.0
    }

    pub const fn nucl(self) -> u8 {
        self.0 >> 6
    }

    pub const fn len(self) -> u8 {
        self.0 & 63
    }

    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }

    pub fn set_nucl(&mut self, nucleotide: u8) {
        *self = Self::new(nucleotide, self.len());
    }

    pub fn set_len(&mut self, len: u8) {
        *self = Self::new(self.nucl(), len);
    }

    pub fn str(self) -> String {
        char::from(nucl(self.nucl()))
            .to_string()
            .repeat(usize::from(self.len()))
    }
}

pub fn to_homopolymer_runs(sequence: &[u8], runs: &mut impl Extend<HomopolymerRun>) {
    let Some((&first, bases)) = sequence.split_first() else {
        return;
    };
    let mut nucleotide = first;
    let mut len = 1_u8;
    for &base in bases {
        if base != nucleotide {
            runs.extend([HomopolymerRun::new(dignucl(nucleotide), len)]);
            nucleotide = base;
            len = 1;
        } else {
            len = len.wrapping_add(1);
        }
    }
    if len > 0 {
        runs.extend([HomopolymerRun::new(dignucl(nucleotide), len)]);
    }
}

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct HSeq<const N: usize = 16> {
    data: [HomopolymerRun; N],
}

// SAFETY: HSeq is transparent over an array of byte-represented runs.
unsafe impl<const N: usize> Zeroable for HSeq<N> {}
unsafe impl<const N: usize> Pod for HSeq<N> {}

impl<const N: usize> HSeq<N> {
    pub const DATA_SIZE: usize = N;
    pub const TOTAL_BYTES: usize = N;

    pub fn new(runs: impl IntoIterator<Item = HomopolymerRun>) -> Self {
        let mut sequence = Self::default();
        for (i, run) in runs.into_iter().enumerate() {
            sequence[i] = run;
        }
        sequence
    }

    pub fn get_data_size(size: usize) -> usize {
        assert_eq!(size, N);
        N
    }

    pub fn iter(
        &self,
    ) -> impl DoubleEndedIterator<Item = &HomopolymerRun> + ExactSizeIterator + '_ {
        self.data.iter()
    }

    pub fn data(&self) -> &[HomopolymerRun; N] {
        &self.data
    }

    pub fn data_size(&self) -> usize {
        Self::DATA_SIZE
    }

    pub fn reverse_complement(&self) -> Self {
        let mut result = *self;
        result.data.reverse();
        for run in &mut result.data {
            run.set_nucl(complement(run.nucl()));
        }
        result
    }

    pub fn size(&self) -> usize {
        self.iter().map(|run| usize::from(run.len())).sum()
    }

    pub fn max_run_length(&self) -> usize {
        self.iter()
            .map(|run| usize::from(run.len()))
            .max()
            .unwrap_or(0)
    }

    pub fn str(&self) -> String {
        let mut text = String::with_capacity(self.size());
        for &run in &self.data {
            text.extend(std::iter::repeat_n(
                char::from(nucl(run.nucl())),
                usize::from(run.len()),
            ));
        }
        text
    }

    pub fn get_hash_data(data: &[HomopolymerRun], seed: u32) -> usize {
        xxh3_64_with_seed(cast_slice(data), u64::from(seed)) as usize
    }

    pub fn get_hash(&self, seed: u32) -> usize {
        Self::get_hash_data(&self.data, seed)
    }
}

impl<const N: usize> Default for HSeq<N> {
    fn default() -> Self {
        Self {
            data: [HomopolymerRun::default(); N],
        }
    }
}

impl<const N: usize> Index<usize> for HSeq<N> {
    type Output = HomopolymerRun;

    fn index(&self, index: usize) -> &Self::Output {
        &self.data[index]
    }
}

impl<const N: usize> IndexMut<usize> for HSeq<N> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.data[index]
    }
}

impl<const N: usize> Not for HSeq<N> {
    type Output = Self;

    fn not(self) -> Self::Output {
        self.reverse_complement()
    }
}

impl<const N: usize> ShlAssign<HomopolymerRun> for HSeq<N> {
    fn shl_assign(&mut self, run: HomopolymerRun) {
        let last = &mut self.data[N - 1];
        if last.nucl() == run.nucl() {
            last.set_len(last.len() + run.len());
            return;
        }
        self.data.rotate_left(1);
        self.data[N - 1] = run;
    }
}

impl<const N: usize> ShlAssign<u8> for HSeq<N> {
    fn shl_assign(&mut self, base: u8) {
        let base = if is_nucl(base) { dignucl(base) } else { base };
        let last = &mut self.data[N - 1];
        if last.nucl() == base {
            last.set_len(last.len() + 1);
            return;
        }
        self.data.rotate_left(1);
        self.data[N - 1] = HomopolymerRun::new(base, 1);
    }
}

impl<const N: usize> Shl<HomopolymerRun> for HSeq<N> {
    type Output = Self;

    fn shl(mut self, run: HomopolymerRun) -> Self::Output {
        self <<= run;
        self
    }
}

impl<const N: usize> Shl<u8> for HSeq<N> {
    type Output = Self;

    fn shl(mut self, base: u8) -> Self::Output {
        self <<= base;
        self
    }
}

impl<const N: usize> Shr<HomopolymerRun> for HSeq<N> {
    type Output = Self;

    fn shr(mut self, run: HomopolymerRun) -> Self::Output {
        let first = &mut self.data[0];
        if first.nucl() == run.nucl() {
            first.set_len(first.len() + run.len());
            return self;
        }
        // The native prepend overload assigns from front to back.
        for i in 0..N - 1 {
            self.data[i + 1] = self.data[i];
        }
        self.data[0] = run;
        self
    }
}

impl<const N: usize> Shr<u8> for HSeq<N> {
    type Output = Self;

    fn shr(mut self, base: u8) -> Self::Output {
        let base = if is_nucl(base) { dignucl(base) } else { base };
        let first = &mut self.data[0];
        if first.nucl() == base {
            first.set_len(first.len() + 1);
            return self;
        }
        for i in 0..N - 1 {
            self.data[i + 1] = self.data[i];
        }
        self.data[0] = HomopolymerRun::new(base, 1);
        self
    }
}

impl<const N: usize> fmt::Display for HSeq<N> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.str())
    }
}

impl<const N: usize> Hash for HSeq<N> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write(cast_slice(&self.data));
    }
}

impl<const N: usize> PackedKmer for HSeq<N> {
    type Word = u8;

    fn get_data_size(k: usize) -> usize {
        Self::get_data_size(k)
    }

    fn data(&self) -> &[Self::Word] {
        cast_slice(self.data())
    }
}

impl<const N: usize> HashKmer for HSeq<N> {
    type Word = u8;

    fn hash(&self, seed: u64) -> usize {
        self.get_hash(seed as u32)
    }

    fn hash_data(data: &[Self::Word], seed: u64) -> usize {
        Self::get_hash_data(cast_slice(data), seed as u32)
    }
}

impl<const N: usize> RawKmer for HSeq<N> {
    fn raw_words(&self) -> &[Self::Word] {
        PackedKmer::data(self)
    }

    fn from_raw(k: u32, data: &[Self::Word]) -> Self {
        let size = Self::get_data_size(k as usize);
        Self::new(data[..size].iter().copied().map(HomopolymerRun::from_raw))
    }
}

impl<const N: usize> RawKmerWord for HSeq<N> {
    fn word_count(k: usize) -> usize {
        Self::get_data_size(k)
    }
}
