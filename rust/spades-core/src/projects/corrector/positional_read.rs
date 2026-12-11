// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use super::variants_table::{MAX_VARIANTS, POS_TO_VAR, Variants, variant_position};

#[derive(Clone, Debug, Default)]
pub struct PositionDescription {
    pub votes: [i32; MAX_VARIANTS],
    pub insertions: BTreeMap<Vec<u8>, i32>,
}

impl PositionDescription {
    pub fn update(&mut self, other: &Self) {
        for (total, vote) in self.votes.iter_mut().zip(other.votes) {
            *total = total.wrapping_add(vote);
        }
        for (insertion, &count) in &other.insertions {
            let total = self.insertions.entry(insertion.clone()).or_default();
            *total = total.wrapping_add(count);
        }
    }

    pub fn found_optimal(&self, current: u8) -> usize {
        let mut best = variant_position(current);
        let mut maximum = self.votes[best];
        for (variant, &votes) in self.votes.iter().enumerate() {
            if maximum < votes
                || (variant == Variants::Insertion as usize
                    && maximum.wrapping_mul(2) < votes.wrapping_mul(3))
            {
                maximum = votes;
                best = variant;
            }
        }
        best
    }

    pub fn total_mapped(&self) -> usize {
        self.votes
            .iter()
            .fold(0usize, |total, &votes| total.wrapping_add(votes as usize))
    }

    pub fn str(&self) -> String {
        let mut text = String::new();
        for (base, count) in POS_TO_VAR.into_iter().zip(self.votes) {
            write!(text, "{}: {count}; ", char::from(base)).expect("writing to String cannot fail");
        }
        text
    }

    pub fn clear(&mut self) {
        self.votes.fill(0);
        self.insertions.clear();
    }
}

pub type PositionDescriptionMap = BTreeMap<usize, PositionDescription>;

#[derive(Clone, Debug)]
pub struct WeightedPositionalRead {
    pub positions: BTreeMap<usize, usize>,
    pub error_num: i32,
    pub non_interesting_error_num: i32,
    pub processed_positions: i32,
    pub weight: f64,
    pub first_pos: usize,
    pub last_pos: usize,
}

impl WeightedPositionalRead {
    pub fn new(
        interesting: &[usize],
        descriptions: &PositionDescriptionMap,
        contig: &[u8],
    ) -> Self {
        let mut positions = BTreeMap::new();
        let mut first_pos = usize::MAX;
        let mut last_pos = 0;
        for &position in interesting {
            first_pos = first_pos.min(position);
            last_pos = last_pos.max(position);
            if let Some(description) = descriptions.get(&position) {
                if let Some(variant) = description.votes.iter().position(|&votes| votes != 0) {
                    positions.insert(position, variant);
                }
            }
        }
        let mut non_interesting_error_num = 0;
        for (&position, description) in descriptions {
            if !positions.contains_key(&position)
                && description.found_optimal(contig[position]) != variant_position(contig[position])
            {
                non_interesting_error_num += 1;
            }
        }
        Self {
            positions,
            error_num: 0,
            non_interesting_error_num,
            processed_positions: 0,
            weight: 0.0,
            first_pos,
            last_pos,
        }
    }

    pub fn is_first(&self, position: usize, direction: i32) -> bool {
        (direction == 1 && position == self.first_pos)
            || (direction == -1 && position == self.last_pos)
    }
}
