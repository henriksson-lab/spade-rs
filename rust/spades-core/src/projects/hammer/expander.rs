// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};

use crate::common::io::reads::single_read::SingleRead;
use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;

use super::config_struct_hammer::HammerConfig;
use super::globals::QualityProbabilities;
use super::kmer_data::{KmerData, for_each_read_batch, trim_ns_and_bad_quality};
use super::kmer_stat::K;
use super::valid_kmer_generator::ValidKmerGenerator;

pub struct Expander<'a> {
    data: &'a KmerData,
    probabilities: &'a QualityProbabilities,
    trim_quality: u8,
    solid: Vec<AtomicBool>,
    changed: AtomicUsize,
}

impl<'a> Expander<'a> {
    pub fn new(
        data: &'a KmerData,
        probabilities: &'a QualityProbabilities,
        trim_quality: u8,
    ) -> Self {
        Self {
            data,
            probabilities,
            trim_quality,
            solid: (0..data.size())
                .map(|index| AtomicBool::new(data[index].good()))
                .collect(),
            changed: AtomicUsize::new(0),
        }
    }

    pub fn changed(&self) -> usize {
        self.changed.load(Relaxed)
    }

    pub fn process(&self, read: &SingleRead) -> bool {
        let (sequence, quality) = trim_ns_and_bad_quality(read, i32::from(self.trim_quality));
        if sequence.len() < K {
            return false;
        }
        let mut covered_by_solid = vec![false; sequence.len()];
        let mut kmer_indices = vec![INVALID_IDX; sequence.len()];
        let mut generator =
            ValidKmerGenerator::<K, 1>::from_sequence(sequence, quality, self.probabilities, 2);
        while generator.has_more() {
            let index = self.data.checking_seq_idx(*generator.kmer());
            if index != INVALID_IDX {
                let position = generator.pos() - 1;
                kmer_indices[position] = index;
                if self.solid[index].load(Relaxed) {
                    covered_by_solid[position..position + K].fill(true);
                }
            }
            generator.advance();
        }
        if covered_by_solid.contains(&false) {
            return false;
        }
        for index in kmer_indices
            .into_iter()
            .filter(|&index| index != INVALID_IDX)
        {
            if !self.solid[index].load(Relaxed) && !self.solid[index].swap(true, Relaxed) {
                self.changed.fetch_add(1, Relaxed);
            }
        }
        false
    }

    pub fn expand(
        data: &mut KmerData,
        config: &HammerConfig,
        probabilities: &QualityProbabilities,
    ) -> io::Result<usize> {
        let threads = config
            .general_max_nthreads
            .min(config.expand_nthreads)
            .max(1) as usize;
        let expander = Expander::new(data, probabilities, config.input_trim_quality as u8);
        for_each_read_batch(config, &mut vec![(); threads], |_, read| {
            expander.process(read);
        })?;
        let changed = expander.changed();
        let solid = expander.solid;
        for (index, is_solid) in solid.into_iter().enumerate() {
            if is_solid.into_inner() {
                data[index].mark_good();
            }
        }
        Ok(changed)
    }
}
