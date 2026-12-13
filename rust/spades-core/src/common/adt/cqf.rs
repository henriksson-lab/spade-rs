// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::sync::{Mutex, MutexGuard, TryLockError};

use spades_gqf::QuotientFilter;

pub type Digest = u64;

fn new_filter(slots: u64, hash_bits: u32, seed: u32) -> io::Result<QuotientFilter> {
    let remainder = hash_bits.checked_sub(slots.trailing_zeros());
    if !cfg!(target_endian = "little")
        || !slots.is_power_of_two()
        || hash_bits >= 64
        || !remainder.is_some_and(|bits| (2..=56).contains(&bits))
        || slots > usize::MAX as u64 / 16
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "unsupported counting quotient filter geometry",
        ));
    }
    QuotientFilter::new(slots, hash_bits, 0, seed)
}

struct FilterState {
    filter: QuotientFilter,
    insertions: usize,
}

impl FilterState {
    fn clear(&mut self) {
        self.filter.reset();
        self.insertions = 0;
    }
}

pub struct Cqf {
    state: Mutex<FilterState>,
    num_slots: u64,
    num_hash_bits: u32,
}

pub(crate) struct FrozenCqf {
    filter: QuotientFilter,
    range_mask: u64,
}

impl FrozenCqf {
    pub(crate) fn lookup(&self, digest: Digest) -> u64 {
        self.filter.count_key_value(digest & self.range_mask, 0)
    }
}

impl Cqf {
    pub fn new(max_n: u64) -> io::Result<Self> {
        let quotient_bits = ((max_n as f64).log2().ceil() as u32).max(7) + 1;
        let slots = 1u64.checked_shl(quotient_bits).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "counting quotient filter too large",
            )
        })?;
        Self::with_seed(slots, quotient_bits + 8, 42)
    }

    pub fn with_slots(num_slots: u64, num_hash_bits: u32) -> io::Result<Self> {
        Self::with_seed(num_slots, num_hash_bits, 239)
    }

    fn with_seed(num_slots: u64, num_hash_bits: u32, seed: u32) -> io::Result<Self> {
        Ok(Self {
            state: Mutex::new(FilterState {
                filter: new_filter(num_slots, num_hash_bits, seed)?,
                insertions: 0,
            }),
            num_slots,
            num_hash_bits,
        })
    }

    fn lock(&self) -> MutexGuard<'_, FilterState> {
        self.state.lock().expect("counting quotient filter mutex")
    }

    fn lock_for_insert(&self, lock: bool, spin: bool) -> Option<MutexGuard<'_, FilterState>> {
        if lock && !spin {
            match self.state.try_lock() {
                Ok(guard) => Some(guard),
                Err(TryLockError::WouldBlock) => None,
                Err(TryLockError::Poisoned(err)) => panic!("counting quotient filter mutex: {err}"),
            }
        } else {
            Some(self.lock())
        }
    }

    pub fn add(&self, digest: Digest, count: u64, lock: bool, spin: bool) -> bool {
        let Some(mut state) = self.lock_for_insert(lock, spin) else {
            return false;
        };
        let key = digest & self.range_mask();
        let inserted = count == 0
            || state
                .filter
                .count_key_value(key, 0)
                .checked_add(count)
                .is_some()
                && state.filter.insert(key, 0, count);
        if inserted {
            state.insertions = state.insertions.wrapping_add(1);
        }
        inserted
    }

    /// Returns false if the count needed inserting and the filter was busy or full.
    pub fn add_capped(&self, digest: Digest, cap: u64, lock: bool, spin: bool) -> bool {
        let Some(mut state) = self.lock_for_insert(lock, spin) else {
            return false;
        };
        state.filter.insert_capped(digest & self.range_mask(), cap)
    }

    pub(crate) fn add_capped_batch(&self, digests: &[Digest], cap: u64) -> bool {
        let mut state = self.lock();
        let mask = self.range_mask();
        let mut complete = true;
        for &digest in digests {
            // Continue after a failed insertion, as in the single-key path.
            complete &= state.filter.insert_capped(digest & mask, cap);
        }
        complete
    }

    pub fn expand(&mut self) -> io::Result<()> {
        let slots = self.num_slots.checked_mul(2).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "counting quotient filter too large",
            )
        })?;
        let mut next = new_filter(slots, self.num_hash_bits, 239)?;
        let state = self
            .state
            .get_mut()
            .expect("counting quotient filter mutex");
        if !next.merge_from(&mut state.filter) {
            return Err(io::Error::other(
                "counting quotient filter expansion failed",
            ));
        }
        state.filter = next;
        self.num_slots = slots;
        Ok(())
    }

    /// A failed merge may leave a partially updated destination.
    pub fn merge(&self, other: &mut Self) -> bool {
        if self.num_hash_bits != other.num_hash_bits {
            return false;
        }
        let other = other
            .state
            .get_mut()
            .expect("counting quotient filter mutex");
        if !self.lock().filter.merge_from(&mut other.filter) {
            return false;
        }
        other.clear();
        true
    }

    pub fn clear(&self) {
        self.lock().clear();
    }

    pub fn full(&self) -> bool {
        self.occupied_slots() >= (0.95 * self.num_slots as f64) as u64
    }

    pub fn insertions(&self) -> usize {
        self.lock().insertions
    }

    pub fn hash_bits(&self) -> u32 {
        self.num_hash_bits
    }

    pub fn range_mask(&self) -> u64 {
        (1u64 << self.num_hash_bits) - 1
    }

    pub fn slots(&self) -> u64 {
        self.num_slots
    }

    pub fn occupied_slots(&self) -> u64 {
        self.lock().filter.metadata().noccupied_slots
    }

    pub fn distinct(&self) -> u64 {
        self.lock().filter.metadata().ndistinct_elts
    }

    pub fn lookup(&self, digest: Digest, _lock: bool) -> u64 {
        self.lock()
            .filter
            .count_key_value(digest & self.range_mask(), 0)
    }

    pub(crate) fn freeze(self) -> FrozenCqf {
        let range_mask = self.range_mask();
        let state = self
            .state
            .into_inner()
            .expect("counting quotient filter mutex");
        FrozenCqf {
            filter: state.filter,
            range_mask,
        }
    }
}

pub struct CqfWithHasher<H> {
    filter: Cqf,
    hasher: H,
}

impl<H> CqfWithHasher<H> {
    pub fn new(max_n: u64, hasher: H) -> io::Result<Self> {
        Ok(Self::from_filter(Cqf::new(max_n)?, hasher))
    }

    pub fn with_slots(num_slots: u64, num_hash_bits: u32, hasher: H) -> io::Result<Self> {
        Ok(Self::from_filter(
            Cqf::with_slots(num_slots, num_hash_bits)?,
            hasher,
        ))
    }

    pub fn from_filter(filter: Cqf, hasher: H) -> Self {
        Self { filter, hasher }
    }

    pub fn replace_hasher(&mut self, hasher: H) {
        self.hasher = hasher;
        self.filter.clear();
    }

    pub fn filter(&self) -> &Cqf {
        &self.filter
    }

    pub fn filter_mut(&mut self) -> &mut Cqf {
        &mut self.filter
    }

    pub fn hasher(&self) -> &H {
        &self.hasher
    }

    pub fn add<T>(&self, value: &T, count: u64, lock: bool, spin: bool) -> bool
    where
        H: Fn(&T) -> Digest,
    {
        self.filter.add((self.hasher)(value), count, lock, spin)
    }

    pub fn add_capped<T>(&self, value: &T, cap: u64, lock: bool, spin: bool) -> bool
    where
        H: Fn(&T) -> Digest,
    {
        self.filter
            .add_capped((self.hasher)(value), cap, lock, spin)
    }

    pub fn lookup<T>(&self, value: &T, lock: bool) -> u64
    where
        H: Fn(&T) -> Digest,
    {
        self.filter.lookup((self.hasher)(value), lock)
    }
}
