// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::cmp::Ordering;
use std::iter::Rev;
use std::marker::PhantomData;
use std::mem::size_of;
use std::ops::Range;
use std::slice::{Iter, IterMut};

use super::small_pod_vector::SmallPodVector;

pub trait KeyCompare<T: ?Sized> {
    fn compare(&self, left: &T, right: &T) -> Ordering;
}

#[derive(Clone, Copy, Debug, Default)]
pub struct NaturalOrder;

impl<T: Ord + ?Sized> KeyCompare<T> for NaturalOrder {
    fn compare(&self, left: &T, right: &T) -> Ordering {
        left.cmp(right)
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct CompareBy<F>(pub F);

impl<T: ?Sized, F: Fn(&T, &T) -> Ordering> KeyCompare<T> for CompareBy<F> {
    fn compare(&self, left: &T, right: &T) -> Ordering {
        (self.0)(left, right)
    }
}

pub trait FlatSetStorage<T>: Default {
    fn as_slice(&self) -> &[T];
    fn as_mut_slice(&mut self) -> &mut [T];
    fn max_size(&self) -> usize;
    fn capacity(&self) -> usize;
    fn reserve(&mut self, count: usize);
    fn shrink_to_fit(&mut self);
    fn clear(&mut self);
    fn insert(&mut self, index: usize, value: T);
    fn extend(&mut self, values: impl IntoIterator<Item = T>);
    fn erase_range(&mut self, range: Range<usize>);
    fn dedup_by(&mut self, equal: impl FnMut(&T, &T) -> bool);
}

impl<T> FlatSetStorage<T> for Vec<T> {
    fn as_slice(&self) -> &[T] {
        self.as_slice()
    }

    fn as_mut_slice(&mut self) -> &mut [T] {
        self.as_mut_slice()
    }

    fn max_size(&self) -> usize {
        isize::MAX as usize / size_of::<T>().max(1)
    }

    fn capacity(&self) -> usize {
        self.capacity()
    }

    fn reserve(&mut self, count: usize) {
        if count > self.capacity() {
            self.reserve(count - self.len());
        }
    }

    fn shrink_to_fit(&mut self) {
        self.shrink_to_fit();
    }

    fn clear(&mut self) {
        self.clear();
    }

    fn insert(&mut self, index: usize, value: T) {
        self.insert(index, value);
    }

    fn extend(&mut self, values: impl IntoIterator<Item = T>) {
        Extend::extend(self, values);
    }

    fn erase_range(&mut self, range: Range<usize>) {
        drop(self.drain(range));
    }

    fn dedup_by(&mut self, mut equal: impl FnMut(&T, &T) -> bool) {
        self.dedup_by(|later, earlier| equal(earlier, later));
    }
}

impl<T: Copy, const INLINE: usize, const MAX_SMALL: usize> FlatSetStorage<T>
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
    fn as_slice(&self) -> &[T] {
        self.as_slice()
    }

    fn as_mut_slice(&mut self) -> &mut [T] {
        self.as_mut_slice()
    }

    fn max_size(&self) -> usize {
        self.max_size()
    }

    fn capacity(&self) -> usize {
        self.capacity()
    }

    fn reserve(&mut self, count: usize) {
        self.reserve(count);
    }

    fn shrink_to_fit(&mut self) {
        self.shrink_to_fit();
    }

    fn clear(&mut self) {
        self.clear();
    }

    fn insert(&mut self, index: usize, value: T) {
        self.insert(index, value);
    }

    fn extend(&mut self, values: impl IntoIterator<Item = T>) {
        for value in values {
            self.push_back(value);
        }
    }

    fn erase_range(&mut self, range: Range<usize>) {
        self.erase_range(range);
    }

    fn dedup_by(&mut self, mut equal: impl FnMut(&T, &T) -> bool) {
        if self.empty() {
            return;
        }
        let mut unique = 1;
        let data = self.as_mut_slice();
        for source in 1..data.len() {
            if !equal(&data[unique - 1], &data[source]) {
                data[unique] = data[source];
                unique += 1;
            }
        }
        self.truncate(unique);
    }
}

#[derive(Clone, Debug)]
pub struct FlatSet<T, C = NaturalOrder, S = Vec<T>> {
    data: S,
    compare: C,
    item: PhantomData<fn() -> T>,
}

impl<T, C, S: FlatSetStorage<T>> FlatSet<T, C, S> {
    pub fn new() -> Self
    where
        C: Default,
    {
        Self::with_comparator(C::default())
    }

    pub fn with_comparator(compare: C) -> Self {
        Self {
            data: S::default(),
            compare,
            item: PhantomData,
        }
    }

    pub fn as_slice(&self) -> &[T] {
        self.data.as_slice()
    }

    pub fn iter(&self) -> Iter<'_, T> {
        self.as_slice().iter()
    }

    /// Keys updated through this iterator must preserve their ordering.
    pub fn iter_mut(&mut self) -> IterMut<'_, T> {
        self.data.as_mut_slice().iter_mut()
    }

    pub fn rev_iter(&self) -> Rev<Iter<'_, T>> {
        self.iter().rev()
    }

    pub fn rev_iter_mut(&mut self) -> Rev<IterMut<'_, T>> {
        self.iter_mut().rev()
    }

    pub fn empty(&self) -> bool {
        self.as_slice().is_empty()
    }

    pub fn size(&self) -> usize {
        self.as_slice().len()
    }

    pub fn max_size(&self) -> usize {
        self.data.max_size()
    }

    pub fn capacity(&self) -> usize {
        self.data.capacity()
    }

    pub fn reserve(&mut self, count: usize) {
        self.data.reserve(count);
    }

    pub fn shrink_to_fit(&mut self) {
        self.data.shrink_to_fit();
    }

    pub fn bytes_used(&self) -> usize {
        self.capacity() * size_of::<T>() + size_of::<S>()
    }

    pub fn erase_index(&mut self, index: usize) -> usize {
        self.erase_range(index..index + 1)
    }

    pub fn erase_range(&mut self, range: Range<usize>) -> usize {
        let start = range.start;
        self.data.erase_range(range);
        start
    }

    pub fn swap(&mut self, other: &mut Self) {
        std::mem::swap(self, other);
    }

    pub fn clear(&mut self) {
        self.data.clear();
    }

    pub fn key_comp(&self) -> &C {
        &self.compare
    }

    pub fn value_comp(&self) -> &C {
        &self.compare
    }
}

impl<T, C: KeyCompare<T>, S: FlatSetStorage<T>> FlatSet<T, C, S> {
    pub fn from_values(values: impl IntoIterator<Item = T>) -> Self
    where
        C: Default,
    {
        let mut set = Self::new();
        set.insert_range(values);
        set
    }

    pub fn insert(&mut self, value: T) -> (usize, bool) {
        self.emplace(value)
    }

    pub fn insert_with_hint(&mut self, hint: usize, value: T) -> usize {
        self.emplace_hint(hint, value)
    }

    pub fn insert_range(&mut self, values: impl IntoIterator<Item = T>) {
        let mut values = values.into_iter();
        loop {
            while self.size() == self.capacity() {
                let Some(value) = values.next() else {
                    return;
                };
                self.emplace(value);
            }

            let size_before = self.size();
            let tail: Vec<T> = values
                .by_ref()
                .take(self.capacity() - size_before)
                .collect();
            if tail.is_empty() {
                return;
            }

            self.data.extend(tail);
            let compare = &self.compare;
            // Stable sorting preserves the old entries and input order for duplicates.
            self.data
                .as_mut_slice()
                .sort_by(|left, right| compare.compare(left, right));
            self.data
                .dedup_by(|left, right| !compare.compare(left, right).is_lt());

            if self.size() == size_before {
                for value in values.by_ref() {
                    if self.emplace(value).1 {
                        break;
                    }
                }
            }
        }
    }

    pub fn erase(&mut self, key: &T) -> usize {
        let Some(index) = self.find_index(key) else {
            return 0;
        };
        self.erase_index(index);
        1
    }

    pub fn emplace(&mut self, value: T) -> (usize, bool) {
        let index = self.lower_bound(&value);
        if index == self.size()
            || self
                .compare
                .compare(&value, &self.as_slice()[index])
                .is_lt()
        {
            self.data.insert(index, value);
            (index, true)
        } else {
            (index, false)
        }
    }

    pub fn emplace_default(&mut self) -> (usize, bool)
    where
        T: Default,
    {
        self.emplace(T::default())
    }

    pub fn emplace_hint(&mut self, hint: usize, value: T) -> usize {
        assert!(hint <= self.size());
        let data = self.as_slice();
        if hint == data.len() || self.compare.compare(&value, &data[hint]).is_lt() {
            if hint == 0 || self.compare.compare(&data[hint - 1], &value).is_lt() {
                self.data.insert(hint, value);
                return hint;
            }
        } else if !self.compare.compare(&data[hint], &value).is_lt() {
            return hint;
        }
        self.emplace(value).0
    }

    pub fn emplace_hint_default(&mut self, hint: usize) -> usize
    where
        T: Default,
    {
        self.emplace_hint(hint, T::default())
    }

    pub fn find(&self, key: &T) -> Option<&T> {
        self.find_index(key).map(|index| &self.as_slice()[index])
    }

    /// The caller must preserve the key's relative order when modifying it.
    pub fn find_mut(&mut self, key: &T) -> Option<&mut T> {
        let index = self.find_index(key)?;
        Some(&mut self.data.as_mut_slice()[index])
    }

    pub fn find_index(&self, key: &T) -> Option<usize> {
        self.binary_find(key)
    }

    pub fn count(&self, key: &T) -> usize {
        usize::from(self.binary_find(key).is_some())
    }

    pub fn lower_bound(&self, key: &T) -> usize {
        self.as_slice()
            .partition_point(|entry| self.compare.compare(entry, key).is_lt())
    }

    pub fn upper_bound(&self, key: &T) -> usize {
        self.as_slice()
            .partition_point(|entry| !self.compare.compare(key, entry).is_lt())
    }

    pub fn equal_range(&self, key: &T) -> Range<usize> {
        self.lower_bound(key)..self.upper_bound(key)
    }

    fn binary_find(&self, key: &T) -> Option<usize> {
        let index = self.lower_bound(key);
        let value = self.as_slice().get(index)?;
        (!self.compare.compare(key, value).is_lt()).then_some(index)
    }
}

impl<T, C: Default, S: FlatSetStorage<T>> Default for FlatSet<T, C, S> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: PartialEq, C, S: FlatSetStorage<T>> PartialEq for FlatSet<T, C, S> {
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<T: Eq, C, S: FlatSetStorage<T>> Eq for FlatSet<T, C, S> {}

impl<T: PartialOrd, C, S: FlatSetStorage<T>> PartialOrd for FlatSet<T, C, S> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.as_slice().partial_cmp(other.as_slice())
    }
}

impl<T: Ord, C, S: FlatSetStorage<T>> Ord for FlatSet<T, C, S> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_slice().cmp(other.as_slice())
    }
}

impl<'a, T, C, S: FlatSetStorage<T>> IntoIterator for &'a FlatSet<T, C, S> {
    type Item = &'a T;
    type IntoIter = Iter<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub fn swap<T, C, S: FlatSetStorage<T>>(left: &mut FlatSet<T, C, S>, right: &mut FlatSet<T, C, S>) {
    left.swap(right);
}
