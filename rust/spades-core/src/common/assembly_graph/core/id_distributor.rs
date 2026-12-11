// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

const WORD_BITS: usize = u64::BITS as usize;

/// Assigns stable, reusable graph IDs from a packed free bitmap.
pub struct ReclaimingIdDistributor {
    last_allocated: usize,
    bias: u64,
    free_map: Vec<u64>,
    size: usize,
}

impl ReclaimingIdDistributor {
    pub fn new(bias: u64, initial_size: usize) -> Self {
        let mut distributor = Self {
            last_allocated: 0,
            bias,
            free_map: Vec::new(),
            size: 0,
        };
        distributor.resize(initial_size);
        distributor
    }

    pub fn resize(&mut self, size: usize) {
        self.free_map.resize(size.div_ceil(WORD_BITS), u64::MAX);
        if size % WORD_BITS != 0 {
            // Set the unused bits so they are free if the bitmap grows again.
            self.free_map[size / WORD_BITS] |= u64::MAX << (size % WORD_BITS);
        }
        self.size = size;
    }

    pub fn allocate(&mut self, offset: u64) -> u64 {
        let hint = (self.last_allocated as u64).wrapping_add(offset);
        let mut index = usize::try_from(hint).map_or(self.size, |hint| self.next_free(hint));
        if index == self.size {
            index = self.next_free(0);
        }
        if index == self.size {
            let size = self
                .size
                .checked_mul(2)
                .expect("graph ID capacity overflow");
            self.resize(size.max(1));
        }
        self.last_allocated = index;
        let id = (index as u64).wrapping_add(self.bias);
        self.acquire(id);
        id
    }

    pub fn free(&self) -> usize {
        let full_words = self.size / WORD_BITS;
        let count: usize = self.free_map[..full_words]
            .iter()
            .map(|word| word.count_ones() as usize)
            .sum();
        let trailing_bits = self.size % WORD_BITS;
        if trailing_bits == 0 {
            return count;
        }
        let mask = (1_u64 << trailing_bits) - 1;
        count + (self.free_map[full_words] & mask).count_ones() as usize
    }

    pub fn size(&self) -> usize {
        self.size
    }

    pub fn max_id(&self) -> u64 {
        (self.size as u64).wrapping_add(self.bias)
    }

    pub fn occupied(&self, id: u64) -> bool {
        let index = self.index_of(id);
        self.free_map[index / WORD_BITS] & (1_u64 << (index % WORD_BITS)) == 0
    }

    pub fn acquire(&mut self, id: u64) {
        let index = self.index_of(id);
        self.free_map[index / WORD_BITS] &= !(1_u64 << (index % WORD_BITS));
    }

    pub fn release(&mut self, id: u64) {
        let index = self.index_of(id);
        self.free_map[index / WORD_BITS] |= 1_u64 << (index % WORD_BITS);
    }

    pub fn clear_state(&mut self) {
        self.last_allocated = 0;
    }

    pub fn ids(&self) -> IdIterator<'_> {
        self.ids_from(self.bias)
    }

    pub fn ids_from(&self, id: u64) -> IdIterator<'_> {
        IdIterator {
            distributor: self,
            next: usize::try_from(id.saturating_sub(self.bias)).unwrap_or(self.size),
        }
    }

    fn next_free(&self, start: usize) -> usize {
        if start >= self.size {
            return self.size;
        }
        let first = start / WORD_BITS;
        let first_mask = u64::MAX << (start % WORD_BITS);
        for (index, word) in self.free_map.iter().enumerate().skip(first) {
            let candidates = if index == first {
                word & first_mask
            } else {
                *word
            };
            if candidates != 0 {
                return (index * WORD_BITS + candidates.trailing_zeros() as usize).min(self.size);
            }
        }
        self.size
    }

    fn index_of(&self, id: u64) -> usize {
        let index = usize::try_from(id.wrapping_sub(self.bias)).expect("out-of-range graph ID");
        assert!(index < self.size, "out-of-range graph ID");
        index
    }
}

/// Iterates over occupied IDs in increasing bitmap order.
pub struct IdIterator<'a> {
    distributor: &'a ReclaimingIdDistributor,
    next: usize,
}

impl Iterator for IdIterator<'_> {
    type Item = u64;

    fn next(&mut self) -> Option<Self::Item> {
        while self.next < self.distributor.size {
            let id = (self.next as u64).wrapping_add(self.distributor.bias);
            self.next += 1;
            if self.distributor.occupied(id) {
                return Some(id);
            }
        }
        None
    }
}

impl std::iter::FusedIterator for IdIterator<'_> {}
