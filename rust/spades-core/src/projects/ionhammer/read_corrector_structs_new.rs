// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{cmp::Ordering, collections::BinaryHeap, sync::Arc};

use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;
use crate::common::sequence::nucl::{dignucl, nucl};

use super::config_struct::HammerConfig;
use super::h_seq::HomopolymerRun;
use super::hkmer::{HKmer, K};
use super::kmer_data::{KmerData, KmerStat};

pub type HRun = HomopolymerRun;

pub fn pop_queue<T: Ord>(queue: &mut BinaryHeap<T>) -> T {
    queue.pop().expect("nonempty corrections queue")
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IonEvent {
    pub nucl: u8,
    pub observed_size: i8,
    pub fixed_size: i8,
    pub is_to_good_correction: bool,
}

impl IonEvent {
    pub fn new(nucl: u8, observed_size: u8, fixed_size: u8, is_to_good_correction: bool) -> Self {
        Self {
            nucl,
            observed_size: observed_size as i8,
            fixed_size: fixed_size as i8,
            is_to_good_correction,
        }
    }

    pub fn fixed_hrun(self) -> HRun {
        HRun::new(self.nucl, self.fixed_size as u8)
    }

    pub fn observed_hrun(self) -> HRun {
        HRun::new(self.nucl, self.observed_size as u8)
    }
}

#[derive(Clone, Default)]
pub struct CorrectedRead {
    runs: Vec<HRun>,
    previous: Option<Arc<CorrectedRead>>,
}

impl CorrectedRead {
    pub fn new(previous: Option<Arc<CorrectedRead>>) -> Self {
        Self::from_runs(Vec::new(), previous)
    }

    pub fn from_runs(runs: Vec<HRun>, previous: Option<Arc<CorrectedRead>>) -> Self {
        Self { runs, previous }
    }

    pub fn add(&mut self, run: HRun) {
        self.runs.push(run);
    }

    pub fn size(&self) -> usize {
        let mut size = 0;
        let mut chunk = Some(self);
        while let Some(read) = chunk {
            size += read
                .runs
                .iter()
                .map(|run| usize::from(run.len()))
                .sum::<usize>();
            chunk = read.previous.as_deref();
        }
        size
    }

    pub fn fill(&self, result: &mut Vec<u8>) {
        let mut chunks = Vec::new();
        let mut chunk = Some(self);
        while let Some(read) = chunk {
            chunks.push(&read.runs);
            chunk = read.previous.as_deref();
        }
        for runs in chunks.into_iter().rev() {
            for run in runs {
                result.extend(std::iter::repeat_n(
                    nucl(run.nucl()),
                    usize::from(run.len()),
                ));
            }
        }
    }

    pub fn to_sequence(&self) -> Vec<u8> {
        let mut result = Vec::with_capacity(self.size() + 10);
        self.fill(&mut result);
        result
    }
}

pub trait CorrectionPenaltyState: Clone {
    fn penalty(&self) -> f64;
}

pub trait PenaltyCalcer {
    type State: CorrectionPenaltyState;

    fn create_state(&self, reversed: bool, read_size: usize) -> Self::State;
    fn update_initial(&self, state: &mut Self::State, event: IonEvent, stat: Option<&KmerStat>);
    fn update(&self, state: &mut Self::State, event: IonEvent, stat: Option<&KmerStat>);
    fn skip(&self, kmer: &HKmer) -> bool;
    fn is_good(&self, kmer: &HKmer) -> bool;
}

#[derive(Clone)]
pub struct CorrectionState<P> {
    penalty_state: P,
    kmer: HKmer,
    current_read: Arc<CorrectedRead>,
    cursor: i16,
    corrections: i16,
}

impl<P: CorrectionPenaltyState> CorrectionState<P> {
    pub fn get_hkmer(&self) -> &HKmer {
        &self.kmer
    }

    pub fn penalty(&self) -> f64 {
        self.penalty_state.penalty()
    }

    pub fn total_corrections(&self) -> usize {
        self.corrections as usize
    }

    pub fn read(&self) -> &CorrectedRead {
        &self.current_read
    }

    pub fn position(&self) -> usize {
        self.cursor as u32 as usize
    }
}

impl<P: CorrectionPenaltyState> Ord for CorrectionState<P> {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.penalty() == other.penalty() {
            self.position().cmp(&other.position())
        } else {
            self.penalty().total_cmp(&other.penalty())
        }
    }
}

impl<P: CorrectionPenaltyState> PartialOrd for CorrectionState<P> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<P: CorrectionPenaltyState> PartialEq for CorrectionState<P> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl<P: CorrectionPenaltyState> Eq for CorrectionState<P> {}

pub struct CorrectionContext<'a> {
    read: Vec<u8>,
    hrun_sizes: Vec<u8>,
    data: &'a KmerData,
    config: &'a HammerConfig,
    reversed: bool,
}

impl<'a> CorrectionContext<'a> {
    pub fn new(data: &'a KmerData, config: &'a HammerConfig, read: &[u8], reversed: bool) -> Self {
        let read: Vec<_> = read.iter().copied().map(dignucl).collect();
        let hrun_sizes = Self::fill_hrun_sizes(&read);
        Self {
            read,
            hrun_sizes,
            data,
            config,
            reversed,
        }
    }

    fn fill_hrun_sizes(read: &[u8]) -> Vec<u8> {
        let mut offset = 0;
        let mut sizes = vec![0; read.len()];
        while offset < read.len() {
            let mut cursor = offset + 1;
            while cursor < read.len() && read[cursor] == read[offset] {
                cursor += 1;
            }
            for (position, size) in sizes.iter_mut().enumerate().take(cursor).skip(offset) {
                // Packed run lengths have six bits. Keep advancing through oversized runs.
                *size = (cursor - position).min(63) as u8;
            }
            offset = cursor;
        }
        sizes
    }

    pub fn get_read(&self) -> &[u8] {
        &self.read
    }

    pub fn get_original_offset(&self, offset: usize) -> usize {
        if self.reversed {
            self.read.len() - offset
        } else {
            offset
        }
    }

    pub fn is_reversed(&self) -> bool {
        self.reversed
    }

    pub fn get_hrun(&self, offset: usize) -> HRun {
        HRun::new(self.read[offset], self.hrun_sizes[offset])
    }

    pub fn try_get_kmer_stats(&self, kmer: &HKmer) -> Option<&KmerStat> {
        let index = self.data.checking_seq_idx(kmer);
        (index != INVALID_IDX).then(|| &self.data[index])
    }

    pub fn skip(&self, kmer: &HKmer) -> bool {
        self.try_get_kmer_stats(kmer)
            .is_some_and(|stat| stat.skip(self.config))
    }
}

pub struct StateBuilder<'a, 'data, C: PenaltyCalcer> {
    penalty_calcer: &'a C,
    context: &'a CorrectionContext<'data>,
    next: CorrectionState<C::State>,
}

impl<'a, 'data, C: PenaltyCalcer> StateBuilder<'a, 'data, C> {
    pub fn new(
        previous: &CorrectionState<C::State>,
        penalty_calcer: &'a C,
        context: &'a CorrectionContext<'data>,
    ) -> Self {
        let mut next = previous.clone();
        next.current_read = Arc::new(CorrectedRead::new(Some(previous.current_read.clone())));
        Self {
            penalty_calcer,
            context,
            next,
        }
    }

    pub fn add_event(&mut self, event: IonEvent) {
        if event.fixed_size != 0 {
            let run = event.fixed_hrun();
            self.next.kmer <<= run;
            Arc::make_mut(&mut self.next.current_read).add(run);
        }
        self.next.cursor = self
            .next
            .cursor
            .wrapping_add(i16::from(event.observed_size));
        self.penalty_calcer.update(
            &mut self.next.penalty_state,
            event,
            self.context.try_get_kmer_stats(&self.next.kmer),
        );
        if event.fixed_size != event.observed_size {
            self.next.corrections = self.next.corrections.wrapping_add(1);
        }
    }

    pub fn build(self) -> CorrectionState<C::State> {
        self.next
    }

    pub fn initial(
        context: &CorrectionContext<'_>,
        penalty: &C,
        skip: usize,
    ) -> CorrectionState<C::State> {
        let read_size = context.get_read().len();
        let mut state = CorrectionState {
            penalty_state: penalty.create_state(context.is_reversed(), read_size),
            kmer: HKmer::default(),
            current_read: Arc::new(CorrectedRead::default()),
            cursor: 0,
            corrections: 0,
        };

        let mut min_skip = 0;
        for _ in 0..K {
            if min_skip >= read_size {
                break;
            }
            min_skip += usize::from(context.get_hrun(min_skip).len());
        }
        let skip = skip.max(min_skip);
        state.cursor = skip as i16;
        let mut offset = 0;
        while offset < skip {
            let run = context.get_hrun(offset);
            state.kmer <<= run;
            Arc::make_mut(&mut state.current_read).add(run);
            penalty.update_initial(
                &mut state.penalty_state,
                IonEvent::new(run.nucl(), run.len(), run.len(), true),
                context.try_get_kmer_stats(&state.kmer),
            );
            offset += usize::from(run.len());
        }
        state
    }
}

pub struct MoveToNextDivergence<'a, 'data, C: PenaltyCalcer> {
    proceeded: Vec<IonEvent>,
    state: &'a mut CorrectionState<C::State>,
    context: &'a CorrectionContext<'data>,
    calcer: &'a C,
    cursor: usize,
}

impl<'a, 'data, C: PenaltyCalcer> MoveToNextDivergence<'a, 'data, C> {
    pub fn new(
        state: &'a mut CorrectionState<C::State>,
        context: &'a CorrectionContext<'data>,
        calcer: &'a C,
    ) -> Self {
        let cursor = state.position();
        Self {
            proceeded: Vec::new(),
            state,
            context,
            calcer,
            cursor,
        }
    }

    pub fn find_next_divergence(&mut self) -> bool {
        let mut current_hkmer = self.state.kmer;
        while self.cursor < self.context.get_read().len() {
            let run = self.context.get_hrun(self.cursor);
            current_hkmer <<= run;
            if !self.calcer.skip(&current_hkmer) {
                break;
            }
            self.proceeded
                .push(IonEvent::new(run.nucl(), run.len(), run.len(), true));
            self.cursor += usize::from(run.len());
        }
        self.cursor != self.state.position()
    }

    pub fn move_state(self) {
        for event in self.proceeded {
            let run = event.fixed_hrun();
            Arc::make_mut(&mut self.state.current_read).add(run);
            self.state.kmer <<= run;
            self.calcer.update(
                &mut self.state.penalty_state,
                event,
                self.context.try_get_kmer_stats(&self.state.kmer),
            );
        }
        self.state.cursor = self.cursor as i16;
    }
}

pub struct SkipMayBeBadHRun<'a, 'data, C: PenaltyCalcer> {
    previous: &'a CorrectionState<C::State>,
    context: &'a CorrectionContext<'data>,
    calcer: &'a C,
}

impl<'a, 'data, C: PenaltyCalcer> SkipMayBeBadHRun<'a, 'data, C> {
    pub fn new(
        previous: &'a CorrectionState<C::State>,
        context: &'a CorrectionContext<'data>,
        calcer: &'a C,
    ) -> Self {
        Self {
            previous,
            context,
            calcer,
        }
    }

    pub fn state(&self) -> CorrectionState<C::State> {
        let mut next = StateBuilder::new(self.previous, self.calcer, self.context);
        let run = self.context.get_hrun(self.previous.position());
        next.add_event(IonEvent::new(run.nucl(), run.len(), run.len(), false));
        next.build()
    }
}

pub struct HRunSizeSearcher<'a> {
    hkmer: HKmer,
    observed_nucl: u8,
    observed_size: u8,
    is_good: &'a dyn Fn(&HKmer) -> bool,
}

impl<'a> HRunSizeSearcher<'a> {
    pub fn new(previous: &HKmer, run: HRun, is_good: &'a dyn Fn(&HKmer) -> bool) -> Self {
        Self {
            hkmer: *previous << run,
            observed_nucl: run.nucl(),
            observed_size: run.len(),
            is_good,
        }
    }

    pub fn without_correction(&mut self) -> IonEvent {
        self.hkmer[K - 1].set_len(self.observed_size);
        IonEvent::new(
            self.observed_nucl,
            self.observed_size,
            self.observed_size,
            (self.is_good)(&self.hkmer),
        )
    }

    pub fn try_find_insertions(&mut self, max_error_size: i8, greedy: bool) -> Vec<IonEvent> {
        let mut results = Vec::with_capacity(max_error_size.max(0) as usize);
        let nuc = self.hkmer[K - 1].nucl();
        for additional in 1..=max_error_size {
            let len = self.observed_size + additional as u8;
            self.hkmer[K - 1].set_len(len);
            if (self.is_good)(&self.hkmer) {
                results.push(IonEvent::new(nuc, self.observed_size, len, true));
                if greedy {
                    break;
                }
            }
        }
        results
    }

    pub fn try_find_all_deletions(&mut self, max_error_size: i8, greedy: bool) -> Vec<IonEvent> {
        let mut results = Vec::with_capacity(max_error_size.max(0) as usize);
        let nuc = self.hkmer[K - 1].nucl();
        let start = (i16::from(self.observed_size) - i16::from(max_error_size)).max(1) as u8;
        for len in (start..self.observed_size).rev() {
            self.hkmer[K - 1].set_len(len);
            if (self.is_good)(&self.hkmer) {
                results.push(IonEvent::new(nuc, self.observed_size, len, true));
                if greedy {
                    break;
                }
            }
        }
        results
    }

    pub fn try_find_insertion(&mut self, max_error_size: i8) -> IonEvent {
        let nuc = self.hkmer[K - 1].nucl();
        for additional in 1..=max_error_size {
            self.hkmer[K - 1].set_len(self.observed_size + additional as u8);
            if (self.is_good)(&self.hkmer) {
                return IonEvent::new(nuc, self.observed_size, self.hkmer[K - 1].len(), true);
            }
        }
        IonEvent::new(nuc, self.observed_size, self.observed_size + 1, false)
    }

    pub fn try_find_deletion(&mut self, max_error_size: i8) -> IonEvent {
        let nuc = self.hkmer[K - 1].nucl();
        let start = (i16::from(self.observed_size) - i16::from(max_error_size)).max(1) as u8;
        for len in (start..self.observed_size).rev() {
            self.hkmer[K - 1].set_len(len);
            if (self.is_good)(&self.hkmer) {
                return IonEvent::new(nuc, self.observed_size, len, true);
            }
        }
        IonEvent::new(
            nuc,
            self.observed_size,
            self.observed_size.wrapping_sub(1),
            false,
        )
    }

    pub fn find(&mut self, max_error_size: i8) -> Vec<IonEvent> {
        let without = self.without_correction();
        if without.is_to_good_correction {
            return vec![without];
        }
        [
            self.try_find_insertion(max_error_size),
            self.try_find_deletion(max_error_size),
        ]
        .into_iter()
        .filter(|event| event.is_to_good_correction)
        .collect()
    }
}

pub struct CorrectLastHRun<'a, 'data, C: PenaltyCalcer> {
    previous: &'a CorrectionState<C::State>,
    context: &'a CorrectionContext<'data>,
    calcer: &'a C,
}

impl<'a, 'data, C: PenaltyCalcer> CorrectLastHRun<'a, 'data, C> {
    pub fn new(
        previous: &'a CorrectionState<C::State>,
        context: &'a CorrectionContext<'data>,
        calcer: &'a C,
    ) -> Self {
        Self {
            previous,
            context,
            calcer,
        }
    }

    fn push_events(
        &self,
        previous: &CorrectionState<C::State>,
        corrections: &mut BinaryHeap<CorrectionState<C::State>>,
        events: impl IntoIterator<Item = IonEvent>,
    ) {
        let mut builder = StateBuilder::new(previous, self.calcer, self.context);
        for event in events {
            builder.add_event(event);
        }
        corrections.push(builder.build());
    }

    fn add_another_nucl_insertions(
        &self,
        run: HRun,
        previous: &CorrectionState<C::State>,
        corrections: &mut BinaryHeap<CorrectionState<C::State>>,
    ) -> bool {
        let mut found = false;
        let kmer = previous.get_hkmer();
        let good = |kmer: &HKmer| self.calcer.is_good(kmer);
        for nuc in 0..4 {
            if nuc == run.nucl() || nuc == kmer[K - 1].nucl() {
                continue;
            }

            let mut insertion = *kmer << HRun::new(nuc, 1);
            for len in 1..=self.context.config.max_from_zero_insertion {
                insertion[K - 1].set_len(len as u8);
                if good(&insertion) {
                    let mut searcher = HRunSizeSearcher::new(&insertion, run, &good);
                    for event in searcher.find(self.context.config.max_second_indel as i8) {
                        if event.is_to_good_correction {
                            self.push_events(
                                previous,
                                corrections,
                                [IonEvent::new(nuc, 0, len as u8, true), event],
                            );
                            found = true;
                        }
                    }
                    break;
                }
            }
        }
        found
    }

    pub fn add_only_simple_corrections(
        &self,
        corrections: &mut BinaryHeap<CorrectionState<C::State>>,
        indel_size: usize,
    ) {
        let cursor = self.previous.position();
        let run = self.context.get_hrun(cursor);
        let good = |kmer: &HKmer| self.calcer.is_good(kmer);
        if !good(self.previous.get_hkmer()) {
            return;
        }

        let mut searcher = HRunSizeSearcher::new(self.previous.get_hkmer(), run, &good);
        let insertion = searcher.try_find_insertion(indel_size as i8);
        if insertion.is_to_good_correction {
            self.push_events(self.previous, corrections, [insertion]);
        }
        let deletion = searcher.try_find_deletion(indel_size as i8);
        if deletion.is_to_good_correction {
            self.push_events(self.previous, corrections, [deletion]);
        }

        if run.len() == 1 && cursor + 1 < self.context.get_read().len() {
            let next_run = self.context.get_hrun(cursor + 1);
            for nuc in 0..4 {
                if nuc == run.nucl() || nuc == next_run.nucl() {
                    continue;
                }

                let kmer = *self.previous.get_hkmer() << HRun::new(nuc, 1);
                if good(&kmer) {
                    self.push_events(
                        self.previous,
                        corrections,
                        [
                            IonEvent::new(run.nucl(), run.len(), 0, true),
                            IonEvent::new(nuc, 0, 1, true),
                        ],
                    );
                }
            }
        } else if run.len() > 2 {
            for nuc in 0..4 {
                if nuc == run.nucl() {
                    continue;
                }

                let mut kmer = *self.previous.get_hkmer();
                kmer <<= HRun::new(run.nucl(), run.len() - 1);
                kmer <<= HRun::new(nuc, 1);
                kmer <<= HRun::new(run.nucl(), 1);
                let max_len = run.len() - 2;
                for i in 0..max_len {
                    kmer[K - 3].set_len(i + 1);
                    kmer[K - 1].set_len(max_len - i);
                    if good(&kmer) {
                        self.push_events(
                            self.previous,
                            corrections,
                            [
                                IonEvent::new(run.nucl(), i + 2, i + 1, true),
                                IonEvent::new(nuc, 0, 1, true),
                                IonEvent::new(run.nucl(), max_len - i, max_len - i, true),
                            ],
                        );
                    }
                }
            }
        }
    }

    pub fn add_possible_corrections(
        &self,
        corrections: &mut BinaryHeap<CorrectionState<C::State>>,
    ) -> bool {
        let cursor = self.previous.position();
        let run = self.context.get_hrun(cursor);
        let read_size = self.context.get_read().len();
        let good = |kmer: &HKmer| self.calcer.is_good(kmer);
        let mut found = false;

        if good(self.previous.get_hkmer()) {
            let mut searcher = HRunSizeSearcher::new(self.previous.get_hkmer(), run, &good);
            for insertion in searcher.try_find_insertions(self.context.config.max_indel as i8, true)
            {
                if insertion.is_to_good_correction {
                    self.push_events(self.previous, corrections, [insertion]);
                    found = true;
                }
            }

            for deletion in searcher.try_find_all_deletions(run.len().max(1) as i8, true) {
                let rest_size = (deletion.observed_size - deletion.fixed_size) as u8;
                if u32::from(rest_size) <= self.context.config.max_indel {
                    self.push_events(self.previous, corrections, [deletion]);
                }

                // Search for a nucleotide inserted between the remainder and the shortened run.
                if rest_size > 1 {
                    let mut builder = StateBuilder::new(self.previous, self.calcer, self.context);
                    builder.add_event(IonEvent::new(
                        deletion.nucl,
                        deletion.fixed_size as u8,
                        deletion.fixed_size as u8,
                        true,
                    ));
                    self.add_another_nucl_insertions(
                        HRun::new(deletion.nucl, rest_size),
                        &builder.build(),
                        corrections,
                    );
                }
                found = true;
            }

            if !found {
                found |= self.add_another_nucl_insertions(run, self.previous, corrections);

                let next_cursor = cursor + usize::from(run.len());
                if next_cursor >= read_size {
                    return found;
                }
                let next_run = self.context.get_hrun(next_cursor);

                if u32::from(run.len()) <= self.context.config.max_full_del {
                    let full_deletion = IonEvent::new(run.nucl(), run.len(), 0, true);
                    if next_run.nucl() != self.previous.get_hkmer()[K - 1].nucl() {
                        self.push_events(self.previous, corrections, [full_deletion]);
                        found = true;
                    } else {
                        self.push_events(
                            self.previous,
                            corrections,
                            [
                                full_deletion,
                                IonEvent::new(next_run.nucl(), next_run.len(), 0, true),
                            ],
                        );
                        let mut builder =
                            StateBuilder::new(self.previous, self.calcer, self.context);
                        builder.add_event(full_deletion);
                        found |= self.add_another_nucl_insertions(
                            next_run,
                            &builder.build(),
                            corrections,
                        );
                    }
                }
            }
        } else {
            for change in [1_i8, -1] {
                if change < 0 && run.len() <= 1 {
                    continue;
                }

                let fixed_len = run.len().wrapping_add_signed(change);
                let mut test = *self.previous.get_hkmer() << HRun::new(run.nucl(), fixed_len);
                let mut local_cursor = cursor + usize::from(run.len());
                for _ in 0..(K - 1) {
                    if local_cursor >= read_size {
                        break;
                    }
                    let cursor_run = self.context.get_hrun(local_cursor);
                    test <<= cursor_run;
                    local_cursor += usize::from(cursor_run.len());
                    if good(&test) {
                        self.push_events(
                            self.previous,
                            corrections,
                            [IonEvent::new(run.nucl(), run.len(), fixed_len, false)],
                        );
                        found = true;
                        break;
                    }
                }
            }
        }
        found
    }
}
