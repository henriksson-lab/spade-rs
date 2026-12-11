// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::cmp::Ordering;
use std::fmt;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Range {
    /// Inclusive position.
    pub start_pos: usize,
    /// Exclusive position.
    pub end_pos: usize,
}

impl Range {
    fn inside(&self, left: usize, right: usize, point: usize) -> bool {
        left <= point && point <= right
    }

    pub fn size(&self) -> usize {
        debug_assert!(self.end_pos >= self.start_pos);
        self.end_pos.wrapping_sub(self.start_pos)
    }

    pub fn shift(&mut self, shift: i32) {
        debug_assert!(shift > 0 || shift.unsigned_abs() as usize <= self.start_pos);
        self.start_pos = self.start_pos.wrapping_add_signed(shift as isize);
        self.end_pos = self.end_pos.wrapping_add_signed(shift as isize);
    }

    pub fn new(start_pos: usize, end_pos: usize) -> Self {
        debug_assert!(end_pos >= start_pos);
        Self { start_pos, end_pos }
    }

    pub fn contains(&self, that: &Self) -> bool {
        self.start_pos <= that.start_pos && self.end_pos >= that.end_pos
    }

    pub fn merge(&self, other: &Self) -> Self {
        Self::new(self.start_pos, other.end_pos)
    }

    pub fn invert(&self, base_length: usize) -> Self {
        debug_assert!(base_length >= self.end_pos);
        Self::new(
            base_length.wrapping_sub(self.end_pos),
            base_length.wrapping_sub(self.start_pos),
        )
    }

    pub fn empty(&self) -> bool {
        self.start_pos == self.end_pos
    }

    pub fn intersect(&self, other: &Self) -> bool {
        self.inside(self.start_pos, self.end_pos, other.start_pos)
            || self.inside(self.start_pos, self.end_pos, other.end_pos)
            || self.inside(other.start_pos, other.end_pos, self.start_pos)
    }

    pub fn intersect_left_of(&self, other: &Self) -> bool {
        self.inside(self.start_pos, self.end_pos, other.start_pos)
            && self.inside(other.start_pos, other.end_pos, self.end_pos)
    }
}

impl PartialOrd for Range {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Range {
    /// Matches C++ `Range::operator<(const Range&) const`.
    fn cmp(&self, other: &Self) -> Ordering {
        if self.start_pos != other.start_pos {
            return self.start_pos.cmp(&other.start_pos);
        }
        self.end_pos.cmp(&other.end_pos)
    }
}

impl fmt::Display for Range {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}, {})", self.start_pos, self.end_pos)
    }
}
