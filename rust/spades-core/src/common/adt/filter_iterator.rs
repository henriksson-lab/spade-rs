// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::iter::{Fuse, FusedIterator};

/// Iterates over the elements for which the predicate holds.
#[derive(Clone)]
pub struct FilterIterator<I, P> {
    iter: Fuse<I>,
    predicate: P,
}

impl<I: Iterator, P> FilterIterator<I, P> {
    pub fn new(iter: I, predicate: P) -> Self {
        Self {
            iter: iter.fuse(),
            predicate,
        }
    }
}

impl<I, P> Iterator for FilterIterator<I, P>
where
    I: Iterator,
    P: FnMut(&I::Item) -> bool,
{
    type Item = I::Item;

    fn next(&mut self) -> Option<Self::Item> {
        self.iter.find(&mut self.predicate)
    }
}

impl<I, P> FusedIterator for FilterIterator<I, P>
where
    I: Iterator,
    P: FnMut(&I::Item) -> bool,
{
}
