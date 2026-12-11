// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::VecDeque;

use super::h_seq::HSeq;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::nucl::is_nucl;

pub struct ValidHKmerGenerator<'a, const K: usize> {
    kmer: HSeq<K>,
    sequence: &'a [u8],
    quality: Option<&'a [u8]>,
    position: usize,
    nlen: usize,
    length: usize,
    begin: usize,
    end: usize,
    correct_probability: f64,
    bad_quality_threshold: u32,
    has_more: bool,
    first: bool,
    last: bool,
    probabilities: VecDeque<(f64, usize)>,
}

impl<'a, const K: usize> ValidHKmerGenerator<'a, K> {
    pub const DEFAULT_BAD_QUALITY_THRESHOLD: u32 = 5;

    pub fn from_read(read: &'a SingleRead, bad_quality_threshold: u32) -> Self {
        let quality = read.get_quality_string();
        Self::new(
            read.get_sequence_string(),
            (!quality.is_empty()).then_some(quality),
            bad_quality_threshold,
        )
    }

    pub fn new(sequence: &'a [u8], quality: Option<&'a [u8]>, bad_quality_threshold: u32) -> Self {
        let mut generator = Self::default();
        generator.reset(sequence, quality, bad_quality_threshold);
        generator
    }

    pub fn reset(
        &mut self,
        sequence: &'a [u8],
        quality: Option<&'a [u8]>,
        bad_quality_threshold: u32,
    ) {
        assert!(K > 0);
        if let Some(quality) = quality {
            assert_eq!(sequence.len(), quality.len());
        }
        self.kmer = HSeq::default();
        self.sequence = sequence;
        self.quality = quality;
        self.position = usize::MAX;
        self.nlen = usize::MAX;
        self.end = usize::MAX;
        self.correct_probability = 0.0;
        self.bad_quality_threshold = bad_quality_threshold;
        self.has_more = true;
        self.first = true;
        self.last = false;
        self.probabilities.clear();
        self.length = 0;
        self.trim_bad_quality();
        self.next();
    }

    pub fn has_more(&self) -> bool {
        self.has_more
    }

    pub fn kmer(&self) -> &HSeq<K> {
        &self.kmer
    }

    pub fn pos(&self) -> usize {
        self.position
    }

    pub fn nlen(&self) -> usize {
        self.nlen
    }

    pub fn trimmed_left(&self) -> usize {
        self.begin
    }

    pub fn trimmed_right(&self) -> usize {
        self.sequence.len().wrapping_sub(self.end)
    }

    pub fn correct_probability(&self) -> f64 {
        (self.correct_probability / self.length as f64).exp()
    }

    fn prob(quality: u32) -> f64 {
        (1.0 - 10.0_f64.powf(-f64::from(quality) / 10.0)).max(1e-40)
    }

    fn get_qual(&self, position: usize) -> u32 {
        if position >= self.sequence.len() {
            1
        } else {
            self.quality.expect("read quality is present")[position] as i8 as u32
        }
    }

    fn trim_bad_quality(&mut self) {
        self.position = 0;
        self.end = self.sequence.len();
        if self.quality.is_some() {
            while self.position < self.sequence.len()
                && self.get_qual(self.position) < self.bad_quality_threshold
            {
                self.position += 1;
            }
            while self.end > self.position
                && self.get_qual(self.end - 1) < self.bad_quality_threshold
            {
                self.end -= 1;
            }
        }
        self.begin = self.position;
    }

    pub fn next(&mut self) {
        if self.last {
            self.has_more = false;
            return;
        }

        let mut remaining = if self.first { K } else { 1 };
        let mut previous = None;
        let mut current_probability = 0.0;
        let mut length = 0;
        self.nlen = 0;
        while remaining != 0 {
            let position = self.position + self.nlen;
            if position >= self.end {
                self.last = true;
                self.has_more = false;
                return;
            }

            let base = self.sequence[position];
            if !is_nucl(base) {
                remaining = K;
                previous = None;
                self.position = position + 1;
                self.nlen = 0;
                length = 0;
                self.length = 0;
                self.correct_probability = 0.0;
                self.probabilities.clear();
                continue;
            }

            if self.quality.is_some() {
                current_probability += Self::prob(self.get_qual(position)).ln();
                length += 1;
            }

            if previous != Some(base) {
                if previous.is_some() {
                    remaining -= 1;
                    self.correct_probability += current_probability;
                    self.length += length;
                    if self.probabilities.len() == K {
                        let (probability, previous_length) =
                            self.probabilities.pop_front().expect("full quality window");
                        self.correct_probability -= probability;
                        self.length -= previous_length;
                    }
                    self.probabilities.push_back((current_probability, length));
                    current_probability = 0.0;
                    length = 0;
                }
                previous = Some(base);
            }

            if remaining != 0 {
                self.kmer <<= base;
                self.nlen += 1;
            }
        }

        self.position += self.nlen;
        self.first = false;
    }
}

impl<const K: usize> Default for ValidHKmerGenerator<'_, K> {
    fn default() -> Self {
        Self {
            kmer: HSeq::default(),
            sequence: &[],
            quality: None,
            position: usize::MAX,
            nlen: usize::MAX,
            length: 0,
            begin: 0,
            end: usize::MAX,
            correct_probability: 0.0,
            bad_quality_threshold: Self::DEFAULT_BAD_QUALITY_THRESHOLD,
            has_more: false,
            first: true,
            last: true,
            probabilities: VecDeque::new(),
        }
    }
}
