// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::id_distributor::{IdIterator, ReclaimingIdDistributor};

/// Stores graph objects addressed by reusable IDs.
///
/// Mutation requires exclusive access. Concurrent graph construction must
/// coordinate writes before calling `emplace` with reserved IDs.
pub struct IdStorage<T> {
    size: usize,
    bias: u64,
    storage: Vec<Option<T>>,
    id_distributor: ReclaimingIdDistributor,
}

impl<T> IdStorage<T> {
    pub fn new(bias: u64) -> Self {
        let id_distributor = ReclaimingIdDistributor::new(bias, 1);
        let mut storage = Self {
            size: 0,
            bias,
            storage: Vec::new(),
            id_distributor,
        };
        storage.resize(1);
        storage
    }

    fn resize(&mut self, size: usize) {
        debug_assert!(size > self.storage.len());
        self.storage.resize_with(size, || None);
    }

    fn index_of(&self, id: u64) -> Option<usize> {
        usize::try_from(id.checked_sub(self.bias)?).ok()
    }

    /// Matches C++ `IdStorage::id_begin` / `IdStorage::id_end`.
    pub fn ids(&self) -> IdIterator<'_> {
        self.id_distributor.ids()
    }

    pub fn ids_from(&self, id: u64) -> IdIterator<'_> {
        self.id_distributor.ids_from(id)
    }

    pub fn max_id(&self) -> u64 {
        self.id_distributor.max_id()
    }

    pub fn reserve(&mut self, size: usize) {
        if self.id_distributor.size() < size {
            self.id_distributor.resize(size);
        }
        if self.storage.len() < size {
            self.resize(size);
        }
    }

    pub fn size(&self) -> usize {
        self.size
    }

    pub fn contains(&self, id: u64) -> bool {
        self.get(id).is_some()
    }

    pub(crate) fn get(&self, id: u64) -> Option<&T> {
        self.storage.get(self.index_of(id)?)?.as_ref()
    }

    pub fn create(&mut self, value: T) -> u64 {
        let id = self.id_distributor.allocate(0);
        let index = self.index_of(id).expect("graph ID out of range");
        while self.storage.len() <= index {
            let size = self
                .storage
                .len()
                .checked_mul(2)
                .and_then(|size| size.checked_add(1))
                .expect("graph storage capacity overflow");
            self.resize(size);
        }

        self.storage[index] = Some(value);
        self.size += 1;
        id
    }

    pub fn emplace(&mut self, id: u64, value: T) -> u64 {
        let index = self.index_of(id).expect("graph ID out of range");
        assert!(index < self.reserved(), "unreserved graph ID");
        assert!(
            !self.id_distributor.occupied(id),
            "graph ID already occupied"
        );
        if self.storage.len() <= index {
            self.resize(index + 1);
        }
        self.id_distributor.acquire(id);
        self.storage[index] = Some(value);
        self.size += 1;
        id
    }

    pub fn erase(&mut self, id: u64) {
        let index = self.index_of(id).expect("graph ID out of range");
        assert!(self.storage[index].is_some(), "graph ID is unoccupied");
        self.storage[index] = None;
        self.id_distributor.release(id);
        self.size -= 1;
    }

    pub fn at(&self, id: u64) -> &T {
        let index = self.index_of(id).expect("graph ID out of range");
        self.storage[index]
            .as_ref()
            .expect("graph ID is unoccupied")
    }

    pub fn at_mut(&mut self, id: u64) -> &mut T {
        let index = self.index_of(id).expect("graph ID out of range");
        self.storage[index]
            .as_mut()
            .expect("graph ID is unoccupied")
    }

    pub fn reserved(&self) -> usize {
        self.id_distributor.size()
    }

    pub fn clear_state(&mut self) {
        self.id_distributor.clear_state();
    }
}
