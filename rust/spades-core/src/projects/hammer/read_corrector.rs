// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cmp::Ordering,
    collections::BinaryHeap,
    io,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};

use crate::common::{
    io::reads::single_read::SingleRead,
    sequence::{
        nucl::{dignucl, is_nucl, nucl},
        sequence_tools::{reverse, reverse_complement},
    },
};

use super::{
    globals::QualityProbabilities,
    kmer_stat::{K, Kmer, KmerStat},
    valid_kmer_generator::ValidKmerGenerator,
};

type Positions = [u16; 4];

const NO_RECENT_CORRECTIONS: Positions = [u16::MAX; 4];

struct State {
    pos: usize,
    sequence: Vec<u8>,
    penalty: f64,
    last: Kmer,
    corrected_positions: Positions,
}

impl PartialEq for State {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for State {}

impl PartialOrd for State {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for State {
    fn cmp(&self, other: &Self) -> Ordering {
        self.penalty
            .partial_cmp(&other.penalty)
            .expect("correction penalties are finite")
            .then_with(|| self.pos.cmp(&other.pos))
    }
}

fn flush_candidates(
    corrections: &mut BinaryHeap<State>,
    candidates: &mut BinaryHeap<State>,
    size_limit: usize,
) {
    if corrections.len() > size_limit {
        if let Some(best) = candidates.pop() {
            corrections.push(best);
        }
    } else {
        while let Some(candidate) = candidates.pop() {
            corrections.push(candidate);
        }
    }
    candidates.clear();
}

pub struct ReadCorrector<'a, L> {
    lookup: L,
    probabilities: &'a QualityProbabilities,
    changed_reads: AtomicUsize,
    changed_nucleotides: AtomicUsize,
    uncorrected_nucleotides: AtomicUsize,
    total_nucleotides: AtomicUsize,
    correct_stats: bool,
}

impl<'a, L: Fn(&Kmer) -> Option<KmerStat>> ReadCorrector<'a, L> {
    pub fn new(lookup: L, probabilities: &'a QualityProbabilities, correct_stats: bool) -> Self {
        Self {
            lookup,
            probabilities,
            changed_reads: AtomicUsize::new(0),
            changed_nucleotides: AtomicUsize::new(0),
            uncorrected_nucleotides: AtomicUsize::new(0),
            total_nucleotides: AtomicUsize::new(0),
            correct_stats,
        }
    }

    pub fn changed_reads(&self) -> usize {
        self.changed_reads.load(Relaxed)
    }

    pub fn changed_nucleotides(&self) -> usize {
        self.changed_nucleotides.load(Relaxed)
    }

    pub fn uncorrected_nucleotides(&self) -> usize {
        self.uncorrected_nucleotides.load(Relaxed)
    }

    pub fn total_nucleotides(&self) -> usize {
        self.total_nucleotides.load(Relaxed)
    }

    fn correct_read_right(&self, sequence: &[u8], quality: &[u8], right_pos: usize) -> Vec<u8> {
        let read_size = sequence.len();
        let size_limit = (100.0 * ((read_size - right_pos) as f64).log2()) as usize + 1;
        let penalty_limit = -((read_size - right_pos) as f64) * 15.0 / 100.0;
        let mut corrections = BinaryHeap::new();
        let mut candidates = BinaryHeap::new();

        corrections.push(State {
            pos: right_pos,
            sequence: sequence.to_vec(),
            penalty: 0.0,
            last: Kmer::from_sequence(sequence, right_pos + 1 - K, K, true),
            corrected_positions: NO_RECENT_CORRECTIONS,
        });

        while let Some(correction) = corrections.pop() {
            let pos = correction.pos + 1;
            if pos == read_size {
                return correction.sequence;
            }
            let base = correction.sequence[pos];
            let high_quality = quality.get(pos).copied().unwrap_or(2) >= 20;
            let mut extended = false;
            if is_nucl(base) {
                let last = correction.last.shift_left(dignucl(base));
                let stat = (self.lookup)(&last);
                let penalty = match stat {
                    Some(stat) if stat.good() => {
                        extended = high_quality;
                        0.0
                    }
                    Some(_) if high_quality => 1.0,
                    Some(_) => 2.0,
                    None if high_quality => 2.0,
                    None => 3.0,
                };
                candidates.push(State {
                    pos,
                    sequence: correction.sequence.clone(),
                    penalty: correction.penalty - penalty,
                    last,
                    corrected_positions: NO_RECENT_CORRECTIONS,
                });
            }

            let clustered = pos.wrapping_sub(usize::from(correction.corrected_positions[0])) < 8;
            if !extended && correction.penalty >= penalty_limit && !clustered {
                let mut positions = correction.corrected_positions;
                positions.rotate_left(1);
                positions[3] = pos as u16;
                for alternate in 0..4 {
                    let nucleotide = nucl(alternate);
                    if nucleotide == base {
                        continue;
                    }
                    let last = correction.last.shift_left(alternate);
                    if !(self.lookup)(&last).is_some_and(|stat| stat.good()) {
                        continue;
                    }
                    let mut corrected = correction.sequence.clone();
                    corrected[pos] = nucleotide;
                    let penalty = if !is_nucl(base) {
                        0.0
                    } else if high_quality {
                        5.0
                    } else {
                        1.0
                    };
                    candidates.push(State {
                        pos,
                        sequence: corrected,
                        penalty: correction.penalty - penalty,
                        last,
                        corrected_positions: positions,
                    });
                }
            }
            flush_candidates(&mut corrections, &mut candidates, size_limit);
        }

        self.uncorrected_nucleotides
            .fetch_add(read_size - right_pos, Relaxed);
        sequence.to_vec()
    }

    pub fn correct_one_read(
        &self,
        read: &mut SingleRead,
        _correct_threshold: bool,
        _discard_singletons: bool,
        _discard_bad: bool,
    ) -> io::Result<bool> {
        let sequence = read.get_sequence_string();
        let quality = read.get_quality_string();
        let read_size = sequence.len();
        let mut best = (0, 0, 0);
        let mut left = 0;
        let mut right = 0_usize;

        let mut generator = ValidKmerGenerator::<K, 1>::new(read, self.probabilities, 2);
        while generator.has_more() {
            let start = generator.pos() - 1;
            if (self.lookup)(generator.kmer()).is_some_and(|stat| stat.good()) {
                if start != right.wrapping_add(2).wrapping_sub(K) {
                    left = start;
                    right = left + K - 1;
                } else {
                    right += 1;
                }
                let length = right - left + 1;
                if length > best.2 {
                    best = (left, right, length);
                }
            }
            generator.advance();
        }

        self.total_nucleotides.fetch_add(read_size, Relaxed);
        let (solid_left, solid_right, solid_len) = best;
        if solid_len != 0 && solid_len != read_size {
            let extended = self.correct_read_right(sequence, quality, solid_right);
            let corrected = reverse_complement(&self.correct_read_right(
                &reverse_complement(&extended),
                &reverse(quality),
                read_size - 1 - solid_left,
            ));
            let changed = sequence
                .iter()
                .zip(&corrected)
                .filter(|(left, right)| left != right)
                .count();
            let mut name = read.name().to_vec();
            if changed != 0 {
                self.changed_reads.fetch_add(1, Relaxed);
                self.changed_nucleotides.fetch_add(changed, Relaxed);
                if self.correct_stats {
                    name.extend_from_slice(format!(" BH:changed:{changed}").as_bytes());
                }
            } else if self.correct_stats {
                name.extend_from_slice(b" BH:failed");
            }

            *read = SingleRead::with_quality(
                name,
                read.comment().to_vec(),
                corrected,
                quality.to_vec(),
                (read.get_left_offset(), read.get_right_offset()),
                true,
            )?;
            return Ok(true);
        }
        if solid_len == read_size && self.correct_stats {
            let mut name = read.name().to_vec();
            name.extend_from_slice(b" BH:ok");
            read.change_name(name);
        }
        Ok(solid_len == read_size)
    }
}
