// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::borrow::Borrow;
use std::cmp::Ordering;
use std::iter::Rev;
use std::mem::size_of;
use std::ops::Range;
use std::slice::{Iter, IterMut};

use super::flat_set::{KeyCompare, NaturalOrder};

#[derive(Clone, Debug)]
pub struct FlatMap<K, V, C = NaturalOrder> {
    data: Vec<(K, V)>,
    compare: C,
}

impl<K, V, C> FlatMap<K, V, C> {
    pub fn new() -> Self
    where
        C: Default,
    {
        Self::with_comparator(C::default())
    }

    pub fn with_comparator(compare: C) -> Self {
        Self {
            data: Vec::new(),
            compare,
        }
    }

    pub fn as_slice(&self) -> &[(K, V)] {
        self.data.as_slice()
    }

    pub fn iter(&self) -> Iter<'_, (K, V)> {
        self.data.iter()
    }

    /// Keys updated through this iterator must preserve their ordering.
    pub fn iter_mut(&mut self) -> IterMut<'_, (K, V)> {
        self.data.iter_mut()
    }

    pub fn rev_iter(&self) -> Rev<Iter<'_, (K, V)>> {
        self.iter().rev()
    }

    pub fn rev_iter_mut(&mut self) -> Rev<IterMut<'_, (K, V)>> {
        self.iter_mut().rev()
    }

    pub fn empty(&self) -> bool {
        self.data.is_empty()
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn max_size(&self) -> usize {
        isize::MAX as usize / size_of::<(K, V)>().max(1)
    }

    pub fn capacity(&self) -> usize {
        self.data.capacity()
    }

    pub fn reserve(&mut self, count: usize) {
        if count > self.capacity() {
            self.data.reserve(count - self.size());
        }
    }

    pub fn shrink_to_fit(&mut self) {
        self.data.shrink_to_fit();
    }

    pub fn bytes_used(&self) -> usize {
        self.capacity() * size_of::<(K, V)>() + size_of::<Vec<(K, V)>>()
    }

    pub fn erase_index(&mut self, index: usize) -> usize {
        self.data.remove(index);
        index
    }

    pub fn erase_range(&mut self, range: Range<usize>) -> usize {
        let start = range.start;
        drop(self.data.drain(range));
        start
    }

    pub fn erase<Q: ?Sized>(&mut self, key: &Q) -> usize
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        let Some(index) = self.find_index(key) else {
            return 0;
        };
        self.erase_index(index);
        1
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

    pub fn find<Q: ?Sized>(&self, key: &Q) -> Option<&(K, V)>
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        self.find_index(key).map(|index| &self.data[index])
    }

    /// The caller must preserve the key's relative order when modifying it.
    pub fn find_mut<Q: ?Sized>(&mut self, key: &Q) -> Option<&mut (K, V)>
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        let index = self.find_index(key)?;
        Some(&mut self.data[index])
    }

    pub fn find_index<Q: ?Sized>(&self, key: &Q) -> Option<usize>
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        self.binary_find(key)
    }

    pub fn count<Q: ?Sized>(&self, key: &Q) -> usize
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        usize::from(self.binary_find(key).is_some())
    }

    pub fn lower_bound<Q: ?Sized>(&self, key: &Q) -> usize
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        self.data
            .partition_point(|(entry, _)| self.compare.compare(entry.borrow(), key).is_lt())
    }

    pub fn upper_bound<Q: ?Sized>(&self, key: &Q) -> usize
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        self.data
            .partition_point(|(entry, _)| !self.compare.compare(key, entry.borrow()).is_lt())
    }

    pub fn equal_range<Q: ?Sized>(&self, key: &Q) -> Range<usize>
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        self.lower_bound(key)..self.upper_bound(key)
    }

    fn binary_find<Q: ?Sized>(&self, key: &Q) -> Option<usize>
    where
        K: Borrow<Q>,
        C: KeyCompare<Q>,
    {
        let index = self.lower_bound(key);
        let (entry, _) = self.data.get(index)?;
        (!self.compare.compare(key, entry.borrow()).is_lt()).then_some(index)
    }
}

impl<K, V, C: KeyCompare<K>> FlatMap<K, V, C> {
    pub fn from_values(values: impl IntoIterator<Item = (K, V)>) -> Self
    where
        C: Default,
    {
        let mut map = Self::new();
        map.insert_range(values);
        map
    }

    pub fn get_or_insert_default(&mut self, key: &K) -> &mut V
    where
        K: Clone,
        V: Default,
    {
        let index = self.lower_bound(key);
        if index == self.size() || self.compare.compare(key, &self.data[index].0).is_lt() {
            self.data.insert(index, (key.clone(), V::default()));
        }
        &mut self.data[index].1
    }

    pub fn get_or_insert_default_owned(&mut self, key: K) -> &mut V
    where
        V: Default,
    {
        let index = self.lower_bound(&key);
        if index == self.size() || self.compare.compare(&key, &self.data[index].0).is_lt() {
            self.data.insert(index, (key, V::default()));
        }
        &mut self.data[index].1
    }

    pub fn insert(&mut self, value: (K, V)) -> (usize, bool) {
        self.emplace(value)
    }

    pub fn insert_with_hint(&mut self, hint: usize, value: (K, V)) -> usize {
        self.emplace_hint(hint, value)
    }

    pub fn insert_range(&mut self, values: impl IntoIterator<Item = (K, V)>) {
        let mut values = values.into_iter();
        loop {
            while self.size() == self.capacity() {
                let Some(value) = values.next() else {
                    return;
                };
                self.emplace(value);
            }

            let size_before = self.size();
            let tail: Vec<(K, V)> = values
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
                .sort_by(|left, right| compare.compare(&left.0, &right.0));
            self.data
                .dedup_by(|later, earlier| !compare.compare(&earlier.0, &later.0).is_lt());

            if self.size() == size_before {
                for value in values.by_ref() {
                    if self.emplace(value).1 {
                        break;
                    }
                }
            }
        }
    }

    pub fn emplace(&mut self, value: (K, V)) -> (usize, bool) {
        let index = self.lower_bound(&value.0);
        if index == self.size() || self.compare.compare(&value.0, &self.data[index].0).is_lt() {
            self.data.insert(index, value);
            (index, true)
        } else {
            (index, false)
        }
    }

    pub fn emplace_default(&mut self) -> (usize, bool)
    where
        K: Default,
        V: Default,
    {
        self.emplace((K::default(), V::default()))
    }

    pub fn emplace_hint(&mut self, hint: usize, value: (K, V)) -> usize {
        assert!(hint <= self.size());
        if hint == self.size() || self.compare.compare(&value.0, &self.data[hint].0).is_lt() {
            if hint == 0
                || self
                    .compare
                    .compare(&self.data[hint - 1].0, &value.0)
                    .is_lt()
            {
                self.data.insert(hint, value);
                return hint;
            }
        } else if !self.compare.compare(&self.data[hint].0, &value.0).is_lt() {
            return hint;
        }
        self.emplace(value).0
    }

    pub fn emplace_hint_default(&mut self, hint: usize) -> usize
    where
        K: Default,
        V: Default,
    {
        self.emplace_hint(hint, (K::default(), V::default()))
    }

    pub fn value_comp(&self) -> impl Fn(&(K, V), &(K, V)) -> Ordering + '_ {
        |left, right| self.compare.compare(&left.0, &right.0)
    }
}

impl<K, V, C: Default> Default for FlatMap<K, V, C> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: PartialEq, V: PartialEq, C> PartialEq for FlatMap<K, V, C> {
    fn eq(&self, other: &Self) -> bool {
        self.data == other.data
    }
}

impl<K: Eq, V: Eq, C> Eq for FlatMap<K, V, C> {}

impl<K: PartialOrd, V: PartialOrd, C> PartialOrd for FlatMap<K, V, C> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.data.partial_cmp(&other.data)
    }
}

impl<K: Ord, V: Ord, C> Ord for FlatMap<K, V, C> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.data.cmp(&other.data)
    }
}

impl<'a, K, V, C> IntoIterator for &'a FlatMap<K, V, C> {
    type Item = &'a (K, V);
    type IntoIter = Iter<'a, (K, V)>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub fn swap<K, V, C>(left: &mut FlatMap<K, V, C>, right: &mut FlatMap<K, V, C>) {
    left.swap(right);
}
