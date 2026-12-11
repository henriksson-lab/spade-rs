// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fmt,
    io::{self, Read, Write},
};

use crate::common::sequence::{nucl::nucl, seq::Seq};

use super::globals::QualityProbabilities;

pub const K: usize = 21;
pub type Kmer = Seq<K, 1>;

pub fn hamdist_kmer(first: &Kmer, second: &Kmer, tau: u32) -> u32 {
    let mut distance = 0;
    for index in 0..K {
        if first.get(index) != second.get(index) {
            distance += 1;
            if distance > tau {
                return distance;
            }
        }
    }
    distance
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub struct NibbleString<const N: usize, const BITS: usize, const WORDS: usize> {
    storage: [u64; WORDS],
}

impl<const N: usize, const BITS: usize, const WORDS: usize> NibbleString<N, BITS, WORDS> {
    const STORAGE_BITS: usize = u64::BITS as usize;
    const MAX_VALUE: u8 = ((1_u16 << BITS) - 1) as u8;

    pub fn new(values: Option<&[u8]>) -> Self {
        assert!((1..=8).contains(&BITS));
        assert_eq!(WORDS, (N * BITS).div_ceil(Self::STORAGE_BITS));
        let mut result = Self::default();
        if let Some(values) = values {
            for (index, &value) in values[..N].iter().enumerate() {
                result.set(index, value);
            }
        }
        result
    }

    pub fn set(&mut self, index: usize, value: u8) {
        assert!(index < N);
        let bit = index * BITS;
        let (word, offset) = (bit / Self::STORAGE_BITS, bit % Self::STORAGE_BITS);
        let mask = u64::from(Self::MAX_VALUE);
        let value = u64::from(value) & mask;
        self.storage[word] = (self.storage[word] & !(mask << offset)) | (value << offset);
        if offset + BITS > Self::STORAGE_BITS {
            let spill = Self::STORAGE_BITS - offset;
            self.storage[word + 1] = (self.storage[word + 1] & !(mask >> spill)) | (value >> spill);
        }
    }

    pub fn get(&self, index: usize) -> u8 {
        assert!(index < N);
        let bit = index * BITS;
        let (word, offset) = (bit / Self::STORAGE_BITS, bit % Self::STORAGE_BITS);
        let mut value = self.storage[word] >> offset;
        if offset + BITS > Self::STORAGE_BITS {
            value |= self.storage[word + 1] << (Self::STORAGE_BITS - offset);
        }
        (value as u8) & Self::MAX_VALUE
    }

    pub fn add_qualities(&mut self, values: &[u8]) {
        for (index, &value) in values[..N].iter().enumerate() {
            self.set(
                index,
                self.get(index).saturating_add(value).min(Self::MAX_VALUE),
            );
        }
    }

    pub fn add_qual_set(&mut self, other: &Self) {
        for index in 0..N {
            self.set(
                index,
                self.get(index)
                    .saturating_add(other.get(index))
                    .min(Self::MAX_VALUE),
            );
        }
    }

    pub fn data(&self) -> &[u64; WORDS] {
        &self.storage
    }

    pub fn data_mut(&mut self) -> &mut [u64; WORDS] {
        &mut self.storage
    }

    pub fn bin_write(&self, stream: &mut (impl Write + ?Sized)) -> io::Result<()> {
        for &word in &self.storage {
            stream.write_all(&word.to_ne_bytes())?;
        }
        Ok(())
    }

    pub fn bin_read(&mut self, stream: &mut (impl Read + ?Sized)) -> io::Result<()> {
        let mut words = [0; WORDS];
        let mut bytes = [0; size_of::<u64>()];
        for word in &mut words {
            stream.read_exact(&mut bytes)?;
            *word = u64::from_ne_bytes(bytes);
        }
        self.storage = words;
        Ok(())
    }
}

impl<const N: usize, const BITS: usize, const WORDS: usize> Default
    for NibbleString<N, BITS, WORDS>
{
    fn default() -> Self {
        Self {
            storage: [0; WORDS],
        }
    }
}

pub type QualBitSet = NibbleString<K, 6, 2>;

#[derive(Clone, Copy)]
pub struct KmerStat {
    pub total_qual: f32,
    count_and_status: u32,
    pub qual: QualBitSet,
}

impl KmerStat {
    const ARCHIVE_LOCK_BIT: u32 = 1 << 31;

    pub fn new(count: u32, total_qual: f32, quality: Option<&[u8]>) -> Self {
        let mut stat = Self {
            total_qual,
            count_and_status: 0,
            qual: QualBitSet::new(quality),
        };
        stat.set_count(count);
        stat
    }

    pub fn count(&self) -> u32 {
        self.count_and_status >> 1
    }

    pub fn set_count(&mut self, count: u32) {
        self.count_and_status = ((count << 1) & !Self::ARCHIVE_LOCK_BIT) | u32::from(self.good());
    }

    pub fn good(&self) -> bool {
        self.count_and_status & 1 != 0
    }

    pub fn mark_good(&mut self) {
        self.count_and_status |= 1;
    }

    pub fn mark_bad(&mut self) {
        self.count_and_status &= !1;
    }

    pub fn get_qual(&self, index: usize) -> u8 {
        self.qual.get(index)
    }

    pub fn bin_write(&self, stream: &mut (impl Write + ?Sized)) -> io::Result<()> {
        stream.write_all(&self.count_and_status.to_ne_bytes())?;
        stream.write_all(&self.total_qual.to_ne_bytes())?;
        self.qual.bin_write(stream)
    }

    pub fn bin_read(&mut self, stream: &mut (impl Read + ?Sized)) -> io::Result<()> {
        let mut bytes = [0; size_of::<u32>()];
        stream.read_exact(&mut bytes)?;
        let count_and_status = u32::from_ne_bytes(bytes) & !Self::ARCHIVE_LOCK_BIT;
        stream.read_exact(&mut bytes)?;
        let total_qual = f32::from_ne_bytes(bytes);
        let mut qual = QualBitSet::default();
        qual.bin_read(stream)?;
        *self = Self {
            total_qual,
            count_and_status,
            qual,
        };
        Ok(())
    }
}

impl Default for KmerStat {
    fn default() -> Self {
        Self::new(0, 1.0, None)
    }
}

impl fmt::Display for KmerStat {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            " ({:>3}, {:>8.6})",
            self.count(),
            1.0 - self.total_qual
        )
    }
}

pub type ExpandedSeq = [u8; K];

pub fn hamdist(first: &ExpandedSeq, second: &ExpandedSeq, tau: u32) -> u32 {
    let mut distance = 0;
    for (&left, &right) in first.iter().zip(second) {
        if left != right {
            distance += 1;
            if distance > tau {
                return distance;
            }
        }
    }
    distance
}

pub struct ExpandedKmer {
    log_probabilities: [[f64; 4]; K],
    count: u32,
    sequence: ExpandedSeq,
}

impl ExpandedKmer {
    pub fn new(kmer: Kmer, stat: &KmerStat, probabilities: &QualityProbabilities) -> Self {
        let sequence = std::array::from_fn(|index| kmer.get(index));
        let log_probabilities = std::array::from_fn(|index| {
            let quality = stat.get_qual(index);
            let mismatch = probabilities.get_rev_prob(quality, true) - 3.0_f64.ln();
            let mut candidates = [mismatch; 4];
            candidates[usize::from(sequence[index])] = probabilities.get_prob(quality, true);
            candidates
        });
        Self {
            log_probabilities,
            count: stat.count(),
            sequence,
        }
    }

    pub fn log_l(&self, center: &ExpandedSeq) -> f64 {
        center
            .iter()
            .enumerate()
            .map(|(index, &base)| self.log_probabilities[index][usize::from(base)])
            .sum()
    }

    pub fn log_l_expanded(&self, center: &Self) -> f64 {
        self.log_l(&center.sequence)
    }

    pub fn log_l_kmer(&self, center: Kmer) -> f64 {
        (0..K)
            .map(|index| self.log_probabilities[index][usize::from(center.get(index))])
            .sum()
    }

    pub fn hamdist(&self, sequence: &ExpandedSeq, tau: u32) -> u32 {
        hamdist(&self.sequence, sequence, tau)
    }

    pub fn hamdist_expanded(&self, other: &Self, tau: u32) -> u32 {
        self.hamdist(&other.sequence, tau)
    }

    pub fn hamdist_kmer(&self, kmer: &Kmer, tau: u32) -> u32 {
        let mut distance = 0;
        for index in 0..K {
            if self.sequence[index] != kmer.get(index) {
                distance += 1;
                if distance > tau {
                    return distance;
                }
            }
        }
        distance
    }

    pub fn count(&self) -> u32 {
        self.count
    }

    pub fn seq(&self) -> ExpandedSeq {
        self.sequence
    }
}

pub fn format_expanded_seq(sequence: &ExpandedSeq) -> String {
    sequence
        .iter()
        .map(|&base| char::from(nucl(base)))
        .collect()
}
