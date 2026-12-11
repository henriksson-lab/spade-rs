// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeSet, BinaryHeap, HashMap, HashSet};
use std::hash::Hash;
use std::sync::Arc;

use super::flat_set::{KeyCompare, NaturalOrder};

/// Stores a key together with any priority needed to order it.
pub trait QueuePriority<T> {
    type Stored: Ord;

    fn get_stored(&self, key: &T) -> Self::Stored;
    fn key(value: &Self::Stored) -> &T;
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Identity;

impl<T: Ord + Clone> QueuePriority<T> for Identity {
    type Stored = T;

    fn get_stored(&self, key: &T) -> T {
        key.clone()
    }

    fn key(value: &T) -> &T {
        value
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PriorityBy<F>(pub F);

impl<T, V, F> QueuePriority<T> for PriorityBy<F>
where
    T: Ord + Clone,
    V: Ord,
    F: Fn(&T) -> V,
{
    type Stored = (V, T);

    fn get_stored(&self, key: &T) -> Self::Stored {
        ((self.0)(key), key.clone())
    }

    fn key(value: &Self::Stored) -> &T {
        &value.1
    }
}

pub trait ErasableQueue<T> {
    fn pop(&mut self) -> Option<T>;
    fn top(&self) -> Option<&T>;
    fn push(&mut self, key: T);
    fn erase(&mut self, key: &T) -> bool;
    fn clear(&mut self);
    fn size(&self) -> usize;

    fn empty(&self) -> bool {
        self.size() == 0
    }

    fn insert(&mut self, values: impl IntoIterator<Item = T>) {
        for key in values {
            self.push(key);
        }
    }
}

pub struct ErasablePriorityQueueKeyDirtyHeap<T, P: QueuePriority<T> = Identity> {
    priority: P,
    queue: BinaryHeap<Reverse<P::Stored>>,
    set: HashSet<P::Stored>,
}

impl<T: Clone, P: QueuePriority<T>> ErasablePriorityQueueKeyDirtyHeap<T, P>
where
    P::Stored: Clone + Hash,
{
    pub fn new(priority: P) -> Self {
        Self {
            priority,
            queue: BinaryHeap::new(),
            set: HashSet::new(),
        }
    }

    pub fn from_values(values: impl IntoIterator<Item = T>, priority: P) -> Self {
        let mut queue = Self::new(priority);
        queue.insert(values);
        queue
    }

    fn skip(&mut self) {
        if self.empty() {
            self.clear();
            return;
        }
        while let Some(Reverse(top)) = self.queue.peek() {
            if self.set.contains(top) {
                return;
            }
            self.queue.pop();
        }
    }

    pub fn compress(&mut self) {
        let stored: Vec<_> = self.set.iter().cloned().map(Reverse).collect();
        self.queue = BinaryHeap::from(stored);
    }
}

impl<T: Clone, P: QueuePriority<T>> ErasableQueue<T> for ErasablePriorityQueueKeyDirtyHeap<T, P>
where
    P::Stored: Clone + Hash,
{
    fn pop(&mut self) -> Option<T> {
        let Reverse(top) = self.queue.pop()?;
        let erased = self.set.remove(&top);
        debug_assert!(erased);
        self.skip();
        Some(P::key(&top).clone())
    }

    fn top(&self) -> Option<&T> {
        self.queue.peek().map(|Reverse(top)| P::key(top))
    }

    fn push(&mut self, key: T) {
        let stored = self.priority.get_stored(&key);
        self.queue.push(Reverse(stored.clone()));
        self.set.insert(stored);
    }

    fn erase(&mut self, key: &T) -> bool {
        let stored = self.priority.get_stored(key);
        let erased = self.set.remove(&stored);
        self.skip();
        if self.set.len().saturating_mul(2) < self.queue.len() {
            self.compress();
        }
        erased
    }

    fn clear(&mut self) {
        self.set.clear();
        self.queue.clear();
    }

    fn size(&self) -> usize {
        self.set.len()
    }
}

impl<T: Clone, P: QueuePriority<T> + Default> Default for ErasablePriorityQueueKeyDirtyHeap<T, P>
where
    P::Stored: Clone + Hash,
{
    fn default() -> Self {
        Self::new(P::default())
    }
}

pub struct ErasablePriorityQueueKey<T, P: QueuePriority<T> = Identity> {
    priority: P,
    storage: BTreeSet<P::Stored>,
}

impl<T: Clone, P: QueuePriority<T>> ErasablePriorityQueueKey<T, P> {
    pub fn new(priority: P) -> Self {
        Self {
            priority,
            storage: BTreeSet::new(),
        }
    }

    pub fn from_values(values: impl IntoIterator<Item = T>, priority: P) -> Self {
        let mut queue = Self::new(priority);
        queue.insert(values);
        queue
    }
}

impl<T: Clone, P: QueuePriority<T>> ErasableQueue<T> for ErasablePriorityQueueKey<T, P> {
    fn pop(&mut self) -> Option<T> {
        self.storage.pop_first().map(|top| P::key(&top).clone())
    }

    fn top(&self) -> Option<&T> {
        self.storage.first().map(P::key)
    }

    fn push(&mut self, key: T) {
        self.storage.insert(self.priority.get_stored(&key));
    }

    fn erase(&mut self, key: &T) -> bool {
        self.storage.remove(&self.priority.get_stored(key))
    }

    fn clear(&mut self) {
        self.storage.clear();
    }

    fn size(&self) -> usize {
        self.storage.len()
    }
}

impl<T: Clone, P: QueuePriority<T> + Default> Default for ErasablePriorityQueueKey<T, P> {
    fn default() -> Self {
        Self::new(P::default())
    }
}

struct ComparatorEntry<T, C> {
    key: T,
    compare: Arc<C>,
}

impl<T, C: KeyCompare<T>> PartialEq for ComparatorEntry<T, C> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl<T, C: KeyCompare<T>> Eq for ComparatorEntry<T, C> {}

impl<T, C: KeyCompare<T>> PartialOrd for ComparatorEntry<T, C> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T, C: KeyCompare<T>> Ord for ComparatorEntry<T, C> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.compare.compare(&self.key, &other.key)
    }
}

pub struct ErasablePriorityQueue<T, C = NaturalOrder> {
    compare: Arc<C>,
    storage: BTreeSet<ComparatorEntry<T, C>>,
}

impl<T: Clone, C: KeyCompare<T>> ErasablePriorityQueue<T, C> {
    pub fn new(compare: C) -> Self {
        Self {
            compare: Arc::new(compare),
            storage: BTreeSet::new(),
        }
    }

    pub fn from_values(values: impl IntoIterator<Item = T>, compare: C) -> Self {
        let mut queue = Self::new(compare);
        queue.insert(values);
        queue
    }
}

impl<T: Clone, C: KeyCompare<T>> ErasableQueue<T> for ErasablePriorityQueue<T, C> {
    fn pop(&mut self) -> Option<T> {
        self.storage.pop_first().map(|entry| entry.key)
    }

    fn top(&self) -> Option<&T> {
        self.storage.first().map(|entry| &entry.key)
    }

    fn push(&mut self, key: T) {
        self.storage.insert(ComparatorEntry {
            key,
            compare: self.compare.clone(),
        });
    }

    fn erase(&mut self, key: &T) -> bool {
        self.storage.remove(&ComparatorEntry {
            key: key.clone(),
            compare: self.compare.clone(),
        })
    }

    fn clear(&mut self) {
        self.storage.clear();
    }

    fn size(&self) -> usize {
        self.storage.len()
    }
}

impl<T: Clone, C: KeyCompare<T> + Default> Default for ErasablePriorityQueue<T, C> {
    fn default() -> Self {
        Self::new(C::default())
    }
}

pub struct IndexedHeapErasablePriorityQueue<T, C = NaturalOrder> {
    heap: Vec<T>,
    index: HashMap<T, usize>,
    compare: C,
}

impl<T: Clone + Eq + Hash, C: KeyCompare<T>> IndexedHeapErasablePriorityQueue<T, C> {
    pub fn new(compare: C) -> Self {
        Self {
            heap: Vec::new(),
            index: HashMap::new(),
            compare,
        }
    }

    pub fn from_values(values: impl IntoIterator<Item = T>, compare: C) -> Self {
        let mut queue = Self::new(compare);
        queue.init(values);
        queue
    }

    fn init(&mut self, values: impl IntoIterator<Item = T>) {
        for value in values {
            if let std::collections::hash_map::Entry::Vacant(entry) =
                self.index.entry(value.clone())
            {
                entry.insert(self.heap.len());
                self.heap.push(value);
            }
        }
        for index in (0..self.heap.len() / 2).rev() {
            self.down(index);
        }
        debug_assert_eq!(self.heap.len(), self.index.len());
    }

    fn down(&mut self, mut index: usize) -> usize {
        while 2 * index + 1 < self.heap.len() {
            let mut child = 2 * index + 1;
            let right = child + 1;
            if right < self.heap.len()
                && self
                    .compare
                    .compare(&self.heap[right], &self.heap[child])
                    .is_lt()
            {
                child = right;
            }
            if !self
                .compare
                .compare(&self.heap[child], &self.heap[index])
                .is_lt()
            {
                break;
            }
            self.swap_positions(index, child);
            index = child;
        }
        index
    }

    fn up(&mut self, mut index: usize) -> usize {
        while index > 0 {
            let parent = (index - 1) / 2;
            if !self
                .compare
                .compare(&self.heap[index], &self.heap[parent])
                .is_lt()
            {
                break;
            }
            self.swap_positions(index, parent);
            index = parent;
        }
        index
    }

    fn swap_positions(&mut self, left: usize, right: usize) {
        self.heap.swap(left, right);
        *self
            .index
            .get_mut(&self.heap[left])
            .expect("heap key is indexed") = left;
        *self
            .index
            .get_mut(&self.heap[right])
            .expect("heap key is indexed") = right;
    }

    fn heap_top(&self) -> Option<&T> {
        self.heap.first()
    }

    fn heap_pop(&mut self) -> Option<T> {
        let top = self.heap_top()?.clone();
        self.erase(&top);
        Some(top)
    }
}

impl<T: Clone + Eq + Hash, C: KeyCompare<T>> ErasableQueue<T>
    for IndexedHeapErasablePriorityQueue<T, C>
{
    fn pop(&mut self) -> Option<T> {
        let top = self.heap_pop();
        debug_assert_eq!(self.heap.len(), self.index.len());
        top
    }

    fn top(&self) -> Option<&T> {
        self.heap_top()
    }

    fn push(&mut self, key: T) {
        let std::collections::hash_map::Entry::Vacant(entry) = self.index.entry(key.clone()) else {
            return;
        };
        let index = self.heap.len();
        entry.insert(index);
        self.heap.push(key);
        self.up(index);
        debug_assert_eq!(self.heap.len(), self.index.len());
    }

    fn erase(&mut self, key: &T) -> bool {
        let Some(index) = self.index.remove(key) else {
            return false;
        };
        self.heap.swap_remove(index);
        if index < self.heap.len() {
            *self
                .index
                .get_mut(&self.heap[index])
                .expect("heap key is indexed") = index;
            if self.up(index) == index {
                self.down(index);
            }
        }
        debug_assert_eq!(self.heap.len(), self.index.len());
        true
    }

    fn clear(&mut self) {
        self.index.clear();
        self.heap.clear();
    }

    fn size(&self) -> usize {
        self.heap.len()
    }
}

impl<T: Clone + Eq + Hash, C: KeyCompare<T> + Default> Default
    for IndexedHeapErasablePriorityQueue<T, C>
{
    fn default() -> Self {
        Self::new(C::default())
    }
}

pub struct DynamicQueueIteratorBase<T, Q> {
    current_actual: bool,
    current_deleted: bool,
    current: Option<T>,
    queue: Q,
}

impl<T: Clone + PartialEq, Q: ErasableQueue<T>> DynamicQueueIteratorBase<T, Q> {
    pub fn from_queue(queue: Q) -> Self {
        Self {
            current_actual: false,
            current_deleted: false,
            current: None,
            queue,
        }
    }

    pub fn insert(&mut self, values: impl IntoIterator<Item = T>) {
        self.queue.insert(values);
    }

    pub fn push(&mut self, value: T) {
        self.queue.push(value);
    }

    pub fn erase(&mut self, value: &T) {
        if self.current_actual && self.current.as_ref() == Some(value) {
            self.current_deleted = true;
        }
        self.queue.erase(value);
    }

    pub fn clear(&mut self) {
        self.queue.clear();
        self.current_actual = false;
        self.current_deleted = false;
        self.current = None;
    }

    pub fn is_end(&self) -> bool {
        self.queue.empty()
    }

    pub fn size(&self) -> usize {
        self.queue.size()
    }

    pub fn current(&mut self) -> Option<&T> {
        if !self.current_actual || self.current_deleted {
            self.current = Some(self.queue.top()?.clone());
            self.current_actual = true;
            self.current_deleted = false;
        }
        self.current.as_ref()
    }

    pub fn advance(&mut self) {
        if !self.current_actual {
            self.queue.pop();
        } else if !self.current_deleted {
            let current = self.current.as_ref().expect("current key is present");
            self.queue.erase(current);
        }
        self.current_actual = false;
    }

    pub fn release_current(&mut self) {
        self.current_actual = false;
    }
}

impl<T: Clone + PartialEq, Q: ErasableQueue<T> + Default> Default
    for DynamicQueueIteratorBase<T, Q>
{
    fn default() -> Self {
        Self::from_queue(Q::default())
    }
}

pub type DynamicQueueIteratorKey<T, P = Identity> =
    DynamicQueueIteratorBase<T, ErasablePriorityQueueKeyDirtyHeap<T, P>>;

impl<T: Clone + PartialEq, P: QueuePriority<T>>
    DynamicQueueIteratorBase<T, ErasablePriorityQueueKeyDirtyHeap<T, P>>
where
    P::Stored: Clone + Hash,
{
    pub fn with_priority(priority: P) -> Self {
        Self::from_queue(ErasablePriorityQueueKeyDirtyHeap::new(priority))
    }
}

pub type DynamicQueueIterator<T, C = NaturalOrder> =
    DynamicQueueIteratorBase<T, IndexedHeapErasablePriorityQueue<T, C>>;

impl<T: Clone + Eq + Hash, C: KeyCompare<T>>
    DynamicQueueIteratorBase<T, IndexedHeapErasablePriorityQueue<T, C>>
{
    pub fn with_comparator(compare: C) -> Self {
        Self::from_queue(IndexedHeapErasablePriorityQueue::new(compare))
    }
}
