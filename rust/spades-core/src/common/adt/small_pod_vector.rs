// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::mem::{MaybeUninit, size_of};
use std::ops::{Deref, DerefMut, Range};
use std::slice::{self, Iter, IterMut};

#[derive(Clone, Debug)]
enum Storage<T: Copy, const INLINE: usize> {
    Inline {
        slots: [MaybeUninit<T>; INLINE],
        len: usize,
    },
    Heap(Vec<T>),
}

/// A vector whose short lists stay inline. As upstream, a heap list reports
/// spare capacity only above the small-storage threshold.
#[derive(Clone, Debug)]
pub struct SmallPodVector<T: Copy, const INLINE: usize = 3, const MAX_SMALL: usize = 7> {
    storage: Storage<T, INLINE>,
}

impl<T: Copy, const INLINE: usize, const MAX_SMALL: usize> SmallPodVector<T, INLINE, MAX_SMALL> {
    pub const fn new() -> Self {
        assert!(INLINE <= MAX_SMALL && MAX_SMALL <= 7);
        Self {
            storage: Storage::Inline {
                slots: [MaybeUninit::uninit(); INLINE],
                len: 0,
            },
        }
    }

    pub fn from_elem(count: usize, value: T) -> Self {
        let mut vector = Self::new();
        vector.assign(count, value);
        vector
    }

    fn grow(&mut self, count: usize, mut make_value: impl FnMut() -> T) {
        match &mut self.storage {
            Storage::Inline { slots, len } if count <= INLINE => {
                if count > *len {
                    for slot in &mut slots[*len..count] {
                        slot.write(make_value());
                    }
                }
                *len = count;
            }
            Storage::Inline { slots, len } => {
                let mut values = Vec::with_capacity(count);
                for slot in &slots[..*len] {
                    // SAFETY: the first len inline slots contain initialized values.
                    values.push(unsafe { *slot.assume_init_ref() });
                }
                values.resize_with(count, make_value);
                self.storage = Storage::Heap(values);
            }
            Storage::Heap(values) if count <= INLINE => {
                let mut slots = [MaybeUninit::uninit(); INLINE];
                for (slot, &value) in slots.iter_mut().zip(&values[..count]) {
                    slot.write(value);
                }
                self.storage = Storage::Inline { slots, len: count };
            }
            Storage::Heap(values) => {
                let was_large = values.len() > MAX_SMALL;
                values.resize_with(count, make_value);
                if was_large && count <= MAX_SMALL {
                    values.shrink_to_fit();
                }
            }
        }
    }

    fn insert_one(&mut self, index: usize, value: T) -> usize {
        let size = self.size();
        assert!(index <= size);
        if index == size {
            self.push_back(value);
            return index;
        }

        self.grow(size + 1, || value);
        let data = self.as_mut_slice();
        data.copy_within(index..size, index + 1);
        data[index] = value;
        index
    }

    pub fn max_size(&self) -> usize {
        usize::MAX / size_of::<T>().max(1)
    }

    pub fn empty(&self) -> bool {
        self.size() == 0
    }

    pub fn size(&self) -> usize {
        match &self.storage {
            Storage::Inline { len, .. } => *len,
            Storage::Heap(values) => values.len(),
        }
    }

    pub fn as_slice(&self) -> &[T] {
        match &self.storage {
            Storage::Inline { slots, len } => {
                // SAFETY: the prefix of this inline buffer contains len initialized T values.
                unsafe { slice::from_raw_parts(slots.as_ptr().cast(), *len) }
            }
            Storage::Heap(values) => values,
        }
    }

    pub fn as_mut_slice(&mut self) -> &mut [T] {
        match &mut self.storage {
            Storage::Inline { slots, len } => {
                // SAFETY: the initialized prefix is backed by the exclusively borrowed buffer.
                unsafe { slice::from_raw_parts_mut(slots.as_mut_ptr().cast(), *len) }
            }
            Storage::Heap(values) => values,
        }
    }

    pub fn capacity(&self) -> usize {
        match &self.storage {
            Storage::Heap(values) if values.len() > MAX_SMALL => values.capacity(),
            _ => self.size(),
        }
    }

    pub fn iter(&self) -> Iter<'_, T> {
        self.as_slice().iter()
    }

    pub fn iter_mut(&mut self) -> IterMut<'_, T> {
        self.as_mut_slice().iter_mut()
    }

    pub fn front(&self) -> Option<&T> {
        self.as_slice().first()
    }

    pub fn front_mut(&mut self) -> Option<&mut T> {
        self.as_mut_slice().first_mut()
    }

    pub fn back(&self) -> Option<&T> {
        self.as_slice().last()
    }

    pub fn back_mut(&mut self) -> Option<&mut T> {
        self.as_mut_slice().last_mut()
    }

    pub fn push_back(&mut self, value: T) {
        self.grow(self.size() + 1, || value);
    }

    pub fn pop_back(&mut self) {
        self.truncate(self.size().saturating_sub(1));
    }

    pub fn pop_back_val(&mut self) -> Option<T> {
        let value = self.back().copied()?;
        self.pop_back();
        Some(value)
    }

    pub fn clear(&mut self) {
        self.truncate(0);
    }

    pub fn resize(&mut self, count: usize)
    where
        T: Default,
    {
        self.grow(count, T::default);
    }

    pub fn resize_with_value(&mut self, count: usize, value: T) {
        self.grow(count, || value);
    }

    pub fn reserve(&mut self, count: usize) {
        if let Storage::Heap(values) = &mut self.storage
            && values.len() > MAX_SMALL
            && count > values.capacity()
        {
            values.reserve(count - values.len());
        }
    }

    pub fn shrink_to_fit(&mut self) {
        if let Storage::Heap(values) = &mut self.storage {
            values.shrink_to_fit();
        }
    }

    pub fn truncate(&mut self, count: usize) {
        if count < self.size() {
            self.grow(count, || unreachable!("truncation cannot add elements"));
        }
    }

    pub fn assign(&mut self, count: usize, value: T) {
        self.resize_with_value(count, value);
        self.as_mut_slice().fill(value);
    }

    pub fn assign_from_slice(&mut self, values: &[T]) {
        if let Some(&first) = values.first() {
            self.resize_with_value(values.len(), first);
            self.as_mut_slice().copy_from_slice(values);
        } else {
            self.clear();
        }
    }

    pub fn erase(&mut self, index: usize) -> usize {
        self.erase_range(index..index + 1)
    }

    pub fn erase_range(&mut self, range: Range<usize>) -> usize {
        let size = self.size();
        assert!(range.start <= range.end && range.end <= size);
        self.as_mut_slice()
            .copy_within(range.end..size, range.start);
        self.truncate(size - range.len());
        range.start
    }

    pub fn insert(&mut self, index: usize, value: T) -> usize {
        self.insert_one(index, value)
    }

    pub fn emplace_back(&mut self, value: T) {
        self.push_back(value);
    }

    pub fn emplace(&mut self, index: usize, value: T) -> usize {
        self.insert(index, value)
    }
}

impl<T: Copy, const INLINE: usize, const MAX_SMALL: usize> Default
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Copy, const INLINE: usize, const MAX_SMALL: usize> Deref
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
    type Target = [T];

    fn deref(&self) -> &Self::Target {
        self.as_slice()
    }
}

impl<T: Copy, const INLINE: usize, const MAX_SMALL: usize> DerefMut
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.as_mut_slice()
    }
}

impl<'a, T: Copy, const INLINE: usize, const MAX_SMALL: usize> IntoIterator
    for &'a SmallPodVector<T, INLINE, MAX_SMALL>
{
    type Item = &'a T;
    type IntoIter = Iter<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'a, T: Copy, const INLINE: usize, const MAX_SMALL: usize> IntoIterator
    for &'a mut SmallPodVector<T, INLINE, MAX_SMALL>
{
    type Item = &'a mut T;
    type IntoIter = IterMut<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

impl<T: Copy + PartialEq, const INLINE: usize, const MAX_SMALL: usize> PartialEq
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<T: Copy + Eq, const INLINE: usize, const MAX_SMALL: usize> Eq
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
}

impl<T: Copy + PartialOrd, const INLINE: usize, const MAX_SMALL: usize> PartialOrd
    for SmallPodVector<T, INLINE, MAX_SMALL>
{
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        self.as_slice().partial_cmp(other.as_slice())
    }
}

pub type HeapAllocatedStorage<T> = SmallPodVector<T, 0>;
pub type PreAllocatedStorage<T, const INLINE: usize = 3> = SmallPodVector<T, INLINE, INLINE>;
pub type HybridAllocatedStorage<T, const INLINE: usize = 3> = SmallPodVector<T, INLINE>;
