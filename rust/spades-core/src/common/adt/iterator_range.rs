// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::iter::{Fuse, FusedIterator};

/// A range from an iterator's current position to its natural or explicit end.
#[derive(Clone)]
pub struct IteratorRange<I> {
    iter: Fuse<I>,
    remaining: Option<usize>,
}

impl<I: Iterator> IteratorRange<I> {
    pub fn new(iter: I) -> Self {
        Self {
            iter: iter.fuse(),
            remaining: None,
        }
    }

    pub fn bounded(iter: I, length: usize) -> Self {
        Self {
            iter: iter.fuse(),
            remaining: Some(length),
        }
    }
}

impl<I: Iterator> Iterator for IteratorRange<I> {
    type Item = I::Item;

    fn next(&mut self) -> Option<Self::Item> {
        self.nth(0)
    }

    fn nth(&mut self, index: usize) -> Option<Self::Item> {
        if let Some(remaining) = &mut self.remaining {
            if index >= *remaining {
                *remaining = 0;
                return None;
            }
            *remaining -= index + 1;
        }
        self.iter.nth(index)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let (min, max) = self.iter.size_hint();
        let Some(remaining) = self.remaining else {
            return (min, max);
        };
        (
            min.min(remaining),
            Some(max.unwrap_or(remaining).min(remaining)),
        )
    }
}

impl<I: ExactSizeIterator> ExactSizeIterator for IteratorRange<I> {}
impl<I: Iterator> FusedIterator for IteratorRange<I> {}

pub fn make_range<I: Iterator>(iter: I) -> IteratorRange<I> {
    IteratorRange::new(iter)
}

pub fn drop_begin<I: Iterator>(mut range: IteratorRange<I>, count: usize) -> IteratorRange<I> {
    if let Some(index) = count.checked_sub(1) {
        range.nth(index);
    }
    range
}

pub fn split_range<I: Iterator + Clone>(
    mut range: IteratorRange<I>,
    count: usize,
) -> Vec<IteratorRange<I>> {
    if count <= 1 {
        return vec![range];
    }

    let (min, max) = range.size_hint();
    let size = if max == Some(min) {
        min
    } else {
        range.clone().count()
    };
    let chunk = size / count + 1;
    let mut result = Vec::new();
    for offset in (0..size).step_by(chunk) {
        let length = chunk.min(size - offset);
        let mut part = range.clone();
        part.remaining = Some(length);
        result.push(part);
        range.nth(length - 1);
    }
    result
}
