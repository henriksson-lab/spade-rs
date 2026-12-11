// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::config_struct::Strategy;
use super::positional_read::{PositionDescription, PositionDescriptionMap, WeightedPositionalRead};
use super::variants_table::{POS_TO_VAR, Variants};

pub type WeightedReadStorage = Vec<WeightedPositionalRead>;

#[derive(Default)]
pub struct InterestingPositionProcessor {
    contig: Vec<u8>,
    is_interesting: Vec<bool>,
    read_ids: Vec<Vec<usize>>,
    weighted_reads: WeightedReadStorage,
    interesting_weights: PositionDescriptionMap,
    changed_weights: PositionDescriptionMap,
}

impl InterestingPositionProcessor {
    const ANCHOR_GAP: usize = 100;
    const ANCHOR_NUM: usize = 6;
    const ERROR_WEIGHT: [i32; 6] = [100, 10, 8, 5, 2, 1];

    pub fn set_contig(&mut self, contig: &[u8]) {
        self.contig = contig.to_vec();
        self.is_interesting.resize(contig.len(), false);
        self.read_ids.resize_with(contig.len(), Vec::new);
    }

    pub fn get_error_weight(index: usize) -> i32 {
        Self::ERROR_WEIGHT.get(index).copied().unwrap_or(0)
    }

    pub fn is_interesting(&self, position: usize) -> bool {
        self.is_interesting[position]
    }

    pub fn get_weights(&self) -> PositionDescriptionMap {
        self.changed_weights.clone()
    }

    pub fn fill_interesting_positions(&mut self, charts: &[PositionDescription]) -> bool {
        let mut any_interesting = false;
        let length = self.contig.len();
        assert_eq!(charts.len(), length);
        for (i, chart) in charts.iter().enumerate() {
            let bases = &chart.votes[..Variants::Deletion as usize];
            let total = bases
                .iter()
                .fold(0i32, |total, &votes| total.wrapping_add(votes));
            let variants = bases
                .iter()
                .filter(|&&votes| {
                    total > 20
                        && f64::from(votes) > 0.1 * f64::from(total)
                        && f64::from(votes) < 0.9 * f64::from(total)
                })
                .count();
            if variants > 1 || self.contig[i] == Variants::Undefined as u8 {
                any_interesting = true;
                self.is_interesting[i] = true;
                let anchor = i / Self::ANCHOR_GAP;
                for block in anchor.saturating_sub(Self::ANCHOR_NUM)
                    ..=anchor.saturating_add(Self::ANCHOR_NUM)
                {
                    let position = block * Self::ANCHOR_GAP;
                    if position < length {
                        self.is_interesting[position] = true;
                    }
                }
            }
        }
        any_interesting
    }

    pub fn update_interesting_read(&mut self, descriptions: &PositionDescriptionMap) {
        let selected: Vec<_> = descriptions
            .keys()
            .copied()
            .filter(|&position| self.is_interesting(position))
            .collect();
        if selected.len() >= 2 {
            let id = self.weighted_reads.len();
            self.weighted_reads.push(WeightedPositionalRead::new(
                &selected,
                descriptions,
                &self.contig,
            ));
            for position in selected {
                self.read_ids[position].push(id);
            }
        }
    }

    pub fn update_interesting_positions(&mut self, strategy: Strategy) {
        let length = self.contig.len();
        for direction in [1, -1] {
            for offset in 0..length {
                let position = if direction == 1 {
                    offset
                } else {
                    length - 1 - offset
                };
                if !self.is_interesting(position) {
                    continue;
                }
                let weights = self.interesting_weights.entry(position).or_default();
                for &id in &self.read_ids[position] {
                    let read = &mut self.weighted_reads[id];
                    let variant = *read.positions.entry(position).or_default();
                    let coefficient = match strategy {
                        Strategy::MappedSquared => read
                            .processed_positions
                            .wrapping_mul(read.processed_positions),
                        Strategy::AllExceptJustStarted => read.is_first(position, direction) as i32,
                        Strategy::AllReads | Strategy::MajorityOnly => 1,
                    };
                    let weight =
                        Self::get_error_weight(read.error_num as usize).wrapping_mul(coefficient);
                    weights.votes[variant] = weights.votes[variant].wrapping_add(weight);
                }
                let selected = weights.found_optimal(self.contig[position]);
                for &id in &self.read_ids[position] {
                    let read = &mut self.weighted_reads[id];
                    if read.positions[&position] == selected {
                        read.processed_positions += 1;
                    } else {
                        read.error_num += 1;
                    }
                }
                if self.contig[position].to_ascii_uppercase() != POS_TO_VAR[selected] {
                    self.changed_weights.insert(position, weights.clone());
                }
                weights.clear();
            }
            for read in &mut self.weighted_reads {
                read.error_num = 0;
                read.processed_positions = 0;
            }
        }
    }
}
