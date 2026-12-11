// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::cmp::Ordering;
use std::ops::{Add, AddAssign, Deref, Index, Sub, SubAssign};
use std::{ptr, slice};

/// A random-access cursor over one borrowed record slice.
///
/// The mmap owner supplies the slice and keeps its records alive. Moving to
/// the end position is allowed, and accessing an element there is checked.
pub struct PointerIterator<'a, T> {
    data: &'a [T],
    position: usize,
}

impl<'a, T> PointerIterator<'a, T> {
    pub const fn new(data: &'a [T]) -> Self {
        Self { data, position: 0 }
    }

    pub fn at(data: &'a [T], position: usize) -> Self {
        assert!(position <= data.len());
        Self { data, position }
    }

    pub fn increment(&mut self) -> &mut Self {
        *self += 1;
        self
    }

    pub fn decrement(&mut self) -> &mut Self {
        *self -= 1;
        self
    }

    pub fn post_increment(&mut self) -> Self {
        let previous = *self;
        self.increment();
        previous
    }

    pub fn post_decrement(&mut self) -> Self {
        let previous = *self;
        self.decrement();
        previous
    }

    pub fn current(&self) -> Option<&'a T> {
        self.data.get(self.position)
    }

    pub fn as_ptr(&self) -> *const T {
        self.data.as_ptr().wrapping_add(self.position)
    }

    pub fn remaining(&self) -> slice::Iter<'a, T> {
        self.data[self.position..].iter()
    }

    fn same_range(&self, other: &Self) -> bool {
        ptr::eq(self.data, other.data)
    }
}

impl<T> Copy for PointerIterator<'_, T> {}

impl<T> Clone for PointerIterator<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Default for PointerIterator<'_, T> {
    fn default() -> Self {
        Self::new(&[])
    }
}

impl<T> Add<isize> for PointerIterator<'_, T> {
    type Output = Self;

    fn add(self, offset: isize) -> Self {
        let position = self
            .position
            .checked_add_signed(offset)
            .expect("record cursor overflow");
        Self::at(self.data, position)
    }
}

impl<T> AddAssign<isize> for PointerIterator<'_, T> {
    fn add_assign(&mut self, offset: isize) {
        *self = *self + offset;
    }
}

impl<T> Sub<isize> for PointerIterator<'_, T> {
    type Output = Self;

    fn sub(self, offset: isize) -> Self {
        let position = self
            .position
            .checked_sub_signed(offset)
            .expect("record cursor overflow");
        Self::at(self.data, position)
    }
}

impl<T> SubAssign<isize> for PointerIterator<'_, T> {
    fn sub_assign(&mut self, offset: isize) {
        *self = *self - offset;
    }
}

impl<T> Sub for PointerIterator<'_, T> {
    type Output = isize;

    fn sub(self, other: Self) -> isize {
        assert!(self.same_range(&other));
        self.position
            .checked_signed_diff(other.position)
            .expect("record cursor distance does not fit in isize")
    }
}

impl<T> PartialEq for PointerIterator<'_, T> {
    fn eq(&self, other: &Self) -> bool {
        self.same_range(other) && self.position == other.position
    }
}

impl<T> Eq for PointerIterator<'_, T> {}

impl<T> PartialOrd for PointerIterator<'_, T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.same_range(other)
            .then(|| self.position.cmp(&other.position))
    }
}

impl<T> Deref for PointerIterator<'_, T> {
    type Target = T;

    fn deref(&self) -> &Self::Target {
        self.current().expect("record cursor is at the end")
    }
}

impl<T> Index<isize> for PointerIterator<'_, T> {
    type Output = T;

    fn index(&self, offset: isize) -> &Self::Output {
        (*self + offset)
            .current()
            .expect("record cursor is at the end")
    }
}

impl<'a, T> Iterator for PointerIterator<'a, T> {
    type Item = &'a T;

    fn next(&mut self) -> Option<Self::Item> {
        let value = self.current()?;
        self.position += 1;
        Some(value)
    }

    fn nth(&mut self, amount: usize) -> Option<Self::Item> {
        self.position = self.position.saturating_add(amount).min(self.data.len());
        self.next()
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.data.len() - self.position;
        (remaining, Some(remaining))
    }
}

impl<T> ExactSizeIterator for PointerIterator<'_, T> {}
