// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::fmt;
use std::iter::{Copied, Zip};
use std::ops::Index;
use std::slice::Iter;

use crate::common::sequence::range::Range;

#[derive(Clone, Debug)]
pub struct Path<E> {
    sequence: Vec<E>,
    start_pos: usize,
    end_pos: usize,
}

impl<E> Path<E> {
    pub fn new(sequence: Vec<E>, start_pos: usize, end_pos: usize) -> Self {
        Self {
            sequence,
            start_pos,
            end_pos,
        }
    }

    pub fn start_pos(&self) -> usize {
        self.start_pos
    }

    pub fn end_pos(&self) -> usize {
        self.end_pos
    }

    pub fn size(&self) -> usize {
        self.sequence.len()
    }

    pub fn sequence(&self) -> &[E] {
        &self.sequence
    }

    pub fn iter(&self) -> Iter<'_, E> {
        self.sequence.iter()
    }
}

impl<E> Default for Path<E> {
    fn default() -> Self {
        Self::new(Vec::new(), usize::MAX, usize::MAX)
    }
}

impl<E> Index<usize> for Path<E> {
    type Output = E;

    fn index(&self, index: usize) -> &Self::Output {
        &self.sequence[index]
    }
}

impl<'a, E> IntoIterator for &'a Path<E> {
    type Item = &'a E;
    type IntoIter = Iter<'a, E>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MappingRange {
    /// Positions on the query sequence.
    pub initial_range: Range,
    /// Positions on the mapped edge.
    pub mapped_range: Range,
    pub quality: f64,
}

impl MappingRange {
    pub fn new(initial_range: Range, mapped_range: Range) -> Self {
        Self::with_quality(initial_range, mapped_range, 1.0)
    }

    pub fn with_quality(initial_range: Range, mapped_range: Range, quality: f64) -> Self {
        Self {
            initial_range,
            mapped_range,
            quality,
        }
    }

    pub fn from_positions(i_start: usize, i_end: usize, m_start: usize, m_end: usize) -> Self {
        Self::new(Range::new(i_start, i_end), Range::new(m_start, m_end))
    }

    pub fn merge(&self, other: &Self) -> Self {
        Self::new(
            self.initial_range.merge(&other.initial_range),
            self.mapped_range.merge(&other.mapped_range),
        )
    }

    pub fn shift_initial(&self, shift: i32) -> Self {
        let mut result = *self;
        result.initial_range.shift(shift);
        result
    }

    pub fn shift(&self, shift: i32) -> Self {
        debug_assert!(self.initial_range.end_pos >= self.initial_range.start_pos);
        if self.empty() || self.mapped_range.end_pos as i32 <= shift.wrapping_neg() {
            return Self::default();
        }
        let mut result = *self;
        result.mapped_range.end_pos = result.mapped_range.end_pos.wrapping_add_signed(shift as isize);
        let shifted_start = result.mapped_range.start_pos.wrapping_add_signed(shift as isize);
        if result.mapped_range.start_pos as i32 <= shift.wrapping_neg() {
            result.initial_range.start_pos = result.initial_range.start_pos.wrapping_sub(shifted_start);
            if result.initial_range.start_pos >= result.initial_range.end_pos {
                result.initial_range.start_pos = result.initial_range.end_pos - 1;
            }
            result.mapped_range.start_pos = 0;
        } else {
            result.mapped_range.start_pos = shifted_start;
        }
        result
    }

    pub fn fit(&self, length: usize) -> Self {
        debug_assert!(self.initial_range.end_pos >= self.initial_range.start_pos);
        if self.empty() || self.mapped_range.start_pos >= length {
            return Self::default();
        }
        let mut result = *self;
        if result.mapped_range.end_pos >= length {
            if result.initial_range.end_pos.wrapping_add(length) < result.mapped_range.end_pos {
                return Self::default();
            }
            result.initial_range.end_pos = result.initial_range.end_pos.wrapping_sub(
                result.mapped_range.end_pos - length,
            );
            result.mapped_range.end_pos = length;
        }
        result
    }

    pub fn empty(&self) -> bool {
        self.initial_range.empty() || self.mapped_range.empty()
    }

    pub fn intersect(&self, other: &Self) -> bool {
        self.initial_range.intersect(&other.initial_range)
            && self.mapped_range.intersect(&other.mapped_range)
    }

    pub fn intersect_left_of(&self, other: &Self) -> bool {
        self.initial_range.intersect_left_of(&other.initial_range)
            && self.mapped_range.intersect_left_of(&other.mapped_range)
    }

    pub fn strictly_continues_with(&self, other: &Self, max_gap: usize, gap_diff: usize) -> bool {
        if self.initial_range.end_pos > other.initial_range.start_pos
            || self.mapped_range.end_pos > other.mapped_range.start_pos
        {
            return false;
        }
        let initial_gap = other.initial_range.start_pos - self.initial_range.end_pos;
        let mapped_gap = other.mapped_range.start_pos - self.mapped_range.end_pos;
        initial_gap <= mapped_gap.wrapping_add(gap_diff)
            && mapped_gap <= initial_gap.wrapping_add(gap_diff)
            && initial_gap <= max_gap
    }

    /// A match in either coordinate system corresponds to upstream `operator==`.
    pub fn matches(&self, other: &Self) -> bool {
        self.initial_range == other.initial_range || self.mapped_range == other.mapped_range
    }
}

impl Default for MappingRange {
    fn default() -> Self {
        Self::new(Range::default(), Range::default())
    }
}

impl PartialEq for MappingRange {
    fn eq(&self, other: &Self) -> bool {
        self.initial_range == other.initial_range && self.mapped_range == other.mapped_range
    }
}

impl Eq for MappingRange {}

impl PartialOrd for MappingRange {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for MappingRange {
    fn cmp(&self, other: &Self) -> Ordering {
        self.initial_range
            .cmp(&other.initial_range)
            .then_with(|| self.mapped_range.cmp(&other.mapped_range))
    }
}

impl fmt::Display for MappingRange {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} --> {}", self.initial_range, self.mapped_range)
    }
}

#[derive(Clone, Debug)]
pub struct MappingPath<E> {
    edges: Vec<E>,
    range_mappings: Vec<MappingRange>,
}

pub type MappingPathIter<'a, E> =
    Zip<Copied<Iter<'a, E>>, Copied<Iter<'a, MappingRange>>>;

impl<E> MappingPath<E> {
    pub fn new() -> Self {
        Self {
            edges: Vec::new(),
            range_mappings: Vec::new(),
        }
    }

    pub fn from_pair(edge: E, range: MappingRange) -> Self {
        Self {
            edges: vec![edge],
            range_mappings: vec![range],
        }
    }

    pub fn from_parts(edges: Vec<E>, range_mappings: Vec<MappingRange>) -> Self {
        assert_eq!(edges.len(), range_mappings.len());
        Self { edges, range_mappings }
    }

    pub fn from_pairs(pairs: impl IntoIterator<Item = (E, MappingRange)>) -> Self {
        let (edges, range_mappings) = pairs.into_iter().unzip();
        Self { edges, range_mappings }
    }

    pub fn size(&self) -> usize {
        self.edges.len()
    }

    pub fn empty(&self) -> bool {
        self.edges.is_empty()
    }

    pub fn mapping_at(&self, index: usize) -> MappingRange {
        self.range_mappings[index]
    }

    pub fn start_pos(&self) -> usize {
        self.range_mappings[0].mapped_range.start_pos
    }

    pub fn end_pos(&self) -> usize {
        self.range_mappings[self.size() - 1].mapped_range.end_pos
    }

    pub fn path(&self) -> Path<E>
    where
        E: Clone,
    {
        if self.empty() {
            Path::default()
        } else {
            Path::new(self.edges.clone(), self.start_pos(), self.end_pos())
        }
    }

    pub fn simple_path(&self) -> &[E] {
        &self.edges
    }

    pub fn join(&mut self, other: &Self, pos_shift: i32)
    where
        E: Clone,
    {
        self.edges.reserve(other.size());
        self.range_mappings.reserve(other.size());
        for (edge, range) in other.edges.iter().zip(&other.range_mappings) {
            let shifted = range.shift_initial(pos_shift);
            self.edges.push(edge.clone());
            self.range_mappings.push(shifted);
        }
    }

    pub fn push_back(&mut self, edge: E, range: MappingRange) {
        self.edges.reserve(1);
        self.range_mappings.reserve(1);
        self.edges.push(edge);
        self.range_mappings.push(range);
    }

    pub fn pop_back(&mut self) -> Option<(E, MappingRange)> {
        self.edges.pop().zip(self.range_mappings.pop())
    }

    pub fn reverse(&mut self) {
        self.edges.reverse();
        self.range_mappings.reverse();
    }

    pub fn clear(&mut self) {
        self.edges.clear();
        self.range_mappings.clear();
    }

    pub fn set(&mut self, pos: usize, edge: E, range: MappingRange) {
        self.edges[pos] = edge;
        self.range_mappings[pos] = range;
    }
}

impl<E: Copy> MappingPath<E> {
    pub fn edge_at(&self, index: usize) -> E {
        self.edges[index]
    }

    pub fn get(&self, index: usize) -> Option<(E, MappingRange)> {
        self.edges.get(index).copied().zip(self.range_mappings.get(index).copied())
    }

    pub fn front(&self) -> Option<(E, MappingRange)> {
        self.get(0)
    }

    pub fn back(&self) -> Option<(E, MappingRange)> {
        self.iter().next_back()
    }

    pub fn iter(&self) -> MappingPathIter<'_, E> {
        self.edges.iter().copied().zip(self.range_mappings.iter().copied())
    }
}

impl<E> Default for MappingPath<E> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a, E: Copy> IntoIterator for &'a MappingPath<E> {
    type Item = (E, MappingRange);
    type IntoIter = MappingPathIter<'a, E>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<E: fmt::Display> fmt::Display for MappingPath<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "MappingPath ( ")?;
        for (edge, mapping) in self.edges.iter().zip(&self.range_mappings) {
            write!(f, "({edge}, {mapping}) ")?;
        }
        write!(f, " )")
    }
}
