// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::{
    io::reads::single_read::SingleRead,
    sequence::{nucl::is_nucl, seq::Seq},
};

use super::globals::QualityProbabilities;

pub struct ValidKmerGenerator<'a, const K: usize, const WORDS: usize> {
    kmer: Seq<K, WORDS>,
    sequence: &'a [u8],
    quality: Option<&'a [u8]>,
    probabilities: &'a QualityProbabilities,
    pos: usize,
    end: usize,
    correct_probability: f64,
    bad_quality_threshold: u8,
    has_more: bool,
    first: bool,
}

impl<'a, const K: usize, const WORDS: usize> ValidKmerGenerator<'a, K, WORDS> {
    pub fn empty(probabilities: &'a QualityProbabilities) -> Self {
        assert!(K > 0);
        Self {
            kmer: Seq::new(),
            sequence: &[],
            quality: None,
            probabilities,
            pos: 0,
            end: 0,
            correct_probability: 1.0,
            bad_quality_threshold: 2,
            has_more: false,
            first: true,
        }
    }

    pub fn new(
        read: &'a SingleRead,
        probabilities: &'a QualityProbabilities,
        threshold: u8,
    ) -> Self {
        let quality = read.get_quality_string();
        Self::from_sequence(
            read.get_sequence_string(),
            (!quality.is_empty()).then_some(quality),
            probabilities,
            threshold,
        )
    }

    pub fn from_sequence(
        sequence: &'a [u8],
        quality: Option<&'a [u8]>,
        probabilities: &'a QualityProbabilities,
        threshold: u8,
    ) -> Self {
        let mut generator = Self::empty(probabilities);
        generator.reset(sequence, quality, threshold);
        generator
    }

    pub fn reset(&mut self, sequence: &'a [u8], quality: Option<&'a [u8]>, threshold: u8) {
        assert!(quality.is_none_or(|quality| quality.len() == sequence.len()));
        self.kmer = Seq::new();
        self.sequence = sequence;
        self.quality = quality;
        self.correct_probability = 1.0;
        self.bad_quality_threshold = threshold;
        self.has_more = true;
        self.first = true;
        self.trim_bad_quality();
        self.advance();
    }

    pub fn has_more(&self) -> bool {
        self.has_more
    }

    pub fn kmer(&self) -> &Seq<K, WORDS> {
        &self.kmer
    }

    /// The one-based start of the current k-mer in the original read.
    pub fn pos(&self) -> usize {
        self.pos
    }

    pub fn correct_probability(&self) -> f64 {
        self.correct_probability
    }

    fn trim_bad_quality(&mut self) {
        self.pos = 0;
        self.end = self.sequence.len();
        if let Some(quality) = self.quality {
            while self.pos < self.end && quality[self.pos] < self.bad_quality_threshold {
                self.pos += 1;
            }
            while self.end > self.pos && quality[self.end - 1] < self.bad_quality_threshold {
                self.end -= 1;
            }
        }
    }

    pub fn advance(&mut self) {
        if self.pos + K > self.end {
            self.has_more = false;
        } else if self.first || !is_nucl(self.sequence[self.pos + K - 1]) {
            self.correct_probability = 1.0;
            let mut start = self.pos;
            let mut index = self.pos;
            while index < self.sequence.len() && index != start + K {
                if let Some(quality) = self.quality {
                    self.correct_probability *= self.probabilities.get_prob(quality[index], false);
                }
                if !is_nucl(self.sequence[index]) {
                    start = index + 1;
                    self.correct_probability = 1.0;
                }
                index += 1;
            }
            if index == start + K {
                self.kmer = Seq::from_sequence(self.sequence, start, K, true);
                self.pos = start + 1;
            } else {
                self.has_more = false;
            }
        } else {
            let incoming = self.pos + K - 1;
            self.kmer = self.kmer.shift_left(self.sequence[incoming]);
            if let Some(quality) = self.quality {
                self.correct_probability *= self.probabilities.get_prob(quality[incoming], false);
                self.correct_probability /=
                    self.probabilities.get_prob(quality[self.pos - 1], false);
            }
            self.pos += 1;
        }
        self.first = false;
    }
}
