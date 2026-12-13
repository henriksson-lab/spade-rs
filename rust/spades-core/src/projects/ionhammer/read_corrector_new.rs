// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    collections::{BTreeMap, BTreeSet, BinaryHeap},
    sync::atomic::{AtomicUsize, Ordering},
};

use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::sequence_tools::reverse_complement;

use super::config_struct::HammerConfig;
use super::kmer_data::KmerData;
use super::read_corrector_structs_new::{
    CorrectLastHRun, CorrectionContext, CorrectionPenaltyState, CorrectionState,
    MoveToNextDivergence, PenaltyCalcer, SkipMayBeBadHRun, StateBuilder, pop_queue,
};

pub trait ReadCorrectionPenalty: PenaltyCalcer {
    fn solid_island(&self, read: &[u8]) -> (usize, usize);
    fn trim_bad_quality(&self, read: &[u8]) -> Vec<u8>;
}

pub trait ReadCorrectionPenaltyFactory {
    type Calcer: ReadCorrectionPenalty;

    fn create(&self, read: &[u8]) -> Self::Calcer;
}

pub struct ReadCorrector<'a, F> {
    data: &'a KmerData,
    config: &'a HammerConfig,
    penalty_calcer_factory: &'a F,
    skipped_reads: AtomicUsize,
    queue_overflow_reads: AtomicUsize,
}

impl<'a, F: ReadCorrectionPenaltyFactory> ReadCorrector<'a, F> {
    pub fn new(kmer_data: &'a KmerData, config: &'a HammerConfig, factory: &'a F) -> Self {
        Self {
            data: kmer_data,
            config,
            penalty_calcer_factory: factory,
            skipped_reads: AtomicUsize::new(0),
            queue_overflow_reads: AtomicUsize::new(0),
        }
    }

    fn flush<P: CorrectionPenaltyState>(
        candidates: &mut BinaryHeap<CorrectionState<P>>,
        corrections: &mut BinaryHeap<CorrectionState<P>>,
        limit: usize,
        read_size: usize,
    ) -> bool {
        if corrections.len() > limit {
            let top = pop_queue(candidates);
            if !top.penalty().is_infinite() {
                corrections.push(top);
            }
            candidates.clear();
            true
        } else {
            while let Some(top) = candidates.pop() {
                if top.total_corrections() > (read_size / 10).max(3) {
                    continue;
                }
                if !top.penalty().is_infinite() {
                    corrections.push(top);
                }
            }
            false
        }
    }

    fn correct_right(
        &self,
        penalty_calcer: &F::Calcer,
        read: Vec<u8>,
        offset: usize,
        reverse: bool,
        is_too_many_corrections: &mut bool,
        make_only_simple_corrections: bool,
    ) -> Vec<u8> {
        if offset >= read.len() {
            return read;
        }

        let context = CorrectionContext::new(self.data, self.config, &read, reverse);
        let mut corrections = BinaryHeap::new();
        let mut candidates = BinaryHeap::new();
        corrections.push(StateBuilder::initial(&context, penalty_calcer, offset));

        let mut visited = BTreeMap::<usize, BTreeSet<usize>>::new();
        let queue_limit = (f64::from(self.config.queue_limit_multiplier)
            * ((read.len() - offset + 1) as f64).log2()) as usize;
        let mut queue_overflow = false;

        while let Some(mut state) = corrections.pop() {
            debug_assert!(state.position() <= read.len());
            let hash = state.get_hkmer().get_hash(0);
            let previous_hashes = visited.entry(state.position()).or_default();
            if !previous_hashes.insert(hash) && !corrections.is_empty() {
                continue;
            }

            if state.position() < read.len() {
                let mut mover = MoveToNextDivergence::new(&mut state, &context, penalty_calcer);
                if mover.find_next_divergence() {
                    mover.move_state();
                }
            }

            if state.position() == read.len() {
                return state.read().to_sequence();
            }

            let run = context.get_hrun(state.position());
            if state.position() + usize::from(run.len()) == read.len() {
                let mut result = state.read().to_sequence();
                result.extend_from_slice(run.str().as_bytes());
                return result;
            }

            candidates.push(SkipMayBeBadHRun::new(&state, &context, penalty_calcer).state());
            let corrector = CorrectLastHRun::new(&state, &context, penalty_calcer);
            if make_only_simple_corrections {
                corrector.add_only_simple_corrections(&mut candidates, 1);
            } else {
                corrector.add_possible_corrections(&mut candidates);
            }
            queue_overflow |=
                Self::flush(&mut candidates, &mut corrections, queue_limit, read.len());
        }

        *is_too_many_corrections = queue_overflow;
        read
    }

    pub fn correct(
        &self,
        read: &SingleRead,
        keep_uncorrected_ends: bool,
        debug: bool,
        simple_passes_count: u32,
        complex_passes_count: u32,
    ) -> Vec<u8> {
        let mut current_read = read.get_sequence_string().to_vec();
        let penalty_calcer = self.penalty_calcer_factory.create(&current_read);
        let mut overflow = false;

        for pass in 0..2 * (simple_passes_count + complex_passes_count) {
            let reverse = pass % 2 == 0;
            let only_simple = pass < 2 * simple_passes_count;
            if reverse {
                current_read = reverse_complement(&current_read);
            }

            let (left, right) = penalty_calcer.solid_island(&current_read);
            let solid_length = right - left;
            if debug {
                eprintln!(
                    "Solid length: {solid_length} / {}\nPosition: {left} / {right}",
                    current_read.len()
                );
            }
            if solid_length == 0 || solid_length == current_read.len() {
                if pass == 0 && solid_length == 0 {
                    self.skipped_reads.fetch_add(1, Ordering::Relaxed);
                }
                break;
            }

            current_read = self.correct_right(
                &penalty_calcer,
                current_read,
                right,
                reverse,
                &mut overflow,
                only_simple,
            );
            if reverse {
                current_read = reverse_complement(&current_read);
            }
        }

        if overflow {
            self.queue_overflow_reads.fetch_add(1, Ordering::Relaxed);
        }
        if !keep_uncorrected_ends {
            return penalty_calcer.trim_bad_quality(&current_read);
        }
        current_read
    }
}

impl<F> Drop for ReadCorrector<'_, F> {
    fn drop(&mut self) {
        let skipped = *self.skipped_reads.get_mut();
        let overflow = *self.queue_overflow_reads.get_mut();
        eprintln!("Skipped reads count: {skipped}");
        if overflow != 0 {
            eprintln!(
                "WARN Too many possible corrections in some reads ({overflow}), something may be wrong"
            );
        }
    }
}
