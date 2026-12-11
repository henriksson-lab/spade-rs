// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::ffi::c_void;
use std::io;
use std::ptr::NonNull;
use std::sync::{Mutex, MutexGuard, TryLockError};

pub type Digest = u64;

unsafe extern "C" {
    fn spades_gqf_new(slots: u64, hash_bits: u32, seed: u32) -> *mut c_void;
    fn spades_gqf_drop(filter: *mut c_void);
    fn spades_gqf_occupied_slots(filter: *const c_void) -> u64;
    fn spades_gqf_distinct(filter: *const c_void) -> u64;
    fn spades_gqf_merge(destination: *mut c_void, source: *mut c_void) -> bool;
    fn qf_reset(filter: *mut c_void);
    fn qf_insert(
        filter: *mut c_void,
        key: u64,
        value: u64,
        count: u64,
        lock: bool,
        spin: bool,
    ) -> bool;
    fn qf_insert_capped(filter: *mut c_void, key: u64, cap: u64, lock: bool, spin: bool) -> bool;
    fn qf_count_key_value(filter: *const c_void, key: u64, value: u64, lock: bool) -> u64;
}

struct NativeFilter(NonNull<c_void>);

// SAFETY: The pointer uniquely owns its native allocation. All calls using
// this allocation occur with exclusive access through the filter mutex.
unsafe impl Send for NativeFilter {}

impl NativeFilter {
    fn new(slots: u64, hash_bits: u32, seed: u32) -> io::Result<Self> {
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
        // SAFETY: Geometry was checked above, and the bridge returns a
        // uniquely owned allocation or a null pointer.
        NonNull::new(unsafe { spades_gqf_new(slots, hash_bits, seed) })
            .map(Self)
            .ok_or_else(|| io::Error::from(io::ErrorKind::OutOfMemory))
    }

    fn as_ptr(&self) -> *mut c_void {
        self.0.as_ptr()
    }

    fn merge(&mut self, source: &mut Self) -> bool {
        // SAFETY: Both filters are distinct and exclusively borrowed.
        unsafe { spades_gqf_merge(self.as_ptr(), source.as_ptr()) }
    }
}

impl Drop for NativeFilter {
    fn drop(&mut self) {
        // SAFETY: The native allocation belongs to this instance alone.
        unsafe { spades_gqf_drop(self.as_ptr()) }
    }
}

struct FilterState {
    native: NativeFilter,
    insertions: usize,
}

impl FilterState {
    fn clear(&mut self) {
        // SAFETY: Exclusive access covers the native filter for this call.
        unsafe { qf_reset(self.native.as_ptr()) };
        self.insertions = 0;
    }
}

pub struct Cqf {
    state: Mutex<FilterState>,
    num_slots: u64,
    num_hash_bits: u32,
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
                native: NativeFilter::new(num_slots, num_hash_bits, seed)?,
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
        // SAFETY: The guard grants exclusive access. Rust performs locking.
        let inserted = unsafe {
            let native = state.native.as_ptr();
            count == 0
                || qf_count_key_value(native, key, 0, false)
                    .checked_add(count)
                    .is_some()
                    && qf_insert(native, key, 0, count, false, false)
        };
        if inserted {
            state.insertions = state.insertions.wrapping_add(1);
        }
        inserted
    }

    /// Returns false if the count needed inserting and the filter was busy or full.
    pub fn add_capped(&self, digest: Digest, cap: u64, lock: bool, spin: bool) -> bool {
        let Some(state) = self.lock_for_insert(lock, spin) else {
            return false;
        };
        // SAFETY: The guard grants exclusive access. Rust performs locking.
        unsafe {
            qf_insert_capped(
                state.native.as_ptr(),
                digest & self.range_mask(),
                cap,
                false,
                false,
            )
        }
    }

    pub fn expand(&mut self) -> io::Result<()> {
        let slots = self.num_slots.checked_mul(2).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "counting quotient filter too large",
            )
        })?;
        let mut next = NativeFilter::new(slots, self.num_hash_bits, 239)?;
        let state = self
            .state
            .get_mut()
            .expect("counting quotient filter mutex");
        if !next.merge(&mut state.native) {
            return Err(io::Error::other(
                "counting quotient filter expansion failed",
            ));
        }
        state.native = next;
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
        if !self.lock().native.merge(&mut other.native) {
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
        let state = self.lock();
        // SAFETY: The native allocation remains live and guarded for this call.
        unsafe { spades_gqf_occupied_slots(state.native.as_ptr()) }
    }

    pub fn distinct(&self) -> u64 {
        let state = self.lock();
        // SAFETY: The native allocation remains live and guarded for this call.
        unsafe { spades_gqf_distinct(state.native.as_ptr()) }
    }

    pub fn lookup(&self, digest: Digest, _lock: bool) -> u64 {
        let state = self.lock();
        // SAFETY: The guard grants exclusive access. Rust performs locking.
        unsafe { qf_count_key_value(state.native.as_ptr(), digest & self.range_mask(), 0, false) }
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
