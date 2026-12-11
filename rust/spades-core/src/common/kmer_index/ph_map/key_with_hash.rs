// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cell::Cell;
use std::fmt;
use std::ops::{Not, Shl, ShlAssign, Shr, ShrAssign};
use std::ptr;

use super::storing_traits::{IndexedKey, InvertableStoring, Minimal, SimpleStoring};
use crate::common::sequence::seq::SequenceSource;

pub trait SequenceIndex<K> {
    fn seq_idx(&self, key: &K) -> usize;
}

pub struct SimpleKeyWithHash<'a, K, H: ?Sized> {
    hash: &'a H,
    key: K,
    idx: Cell<Option<usize>>,
}

impl<'a, K, H: ?Sized> SimpleKeyWithHash<'a, K, H> {
    pub fn new(key: K, hash: &'a H) -> Self {
        Self {
            hash,
            key,
            idx: Cell::new(None),
        }
    }

    fn set_key(&mut self, key: K) {
        self.idx.set(None);
        self.key = key;
    }

    pub fn key(&self) -> K
    where
        K: Clone,
    {
        self.key.clone()
    }

    pub fn assign_from(&mut self, that: &Self)
    where
        K: Clone,
    {
        if ptr::eq(self, that) {
            return;
        }
        self.key.clone_from(&that.key);
        self.idx.set(that.idx.get());
    }

    /// Matches the C++ equality shortcut when both keys have cached indices.
    /// Use for indexed values where the perfect hash has unique indices.
    pub fn same_index_or_key(&self, that: &Self) -> bool
    where
        K: PartialEq,
    {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(ptr::eq(self.hash, that.hash));
        if let (Some(a), Some(b)) = (self.idx.get(), that.idx.get()) {
            return a == b;
        }
        self.key == that.key
    }

    pub fn get(&self, i: usize) -> u8
    where
        K: SequenceSource,
    {
        self.key.get(i)
    }

    pub const fn is_minimal(&self) -> bool {
        true
    }
}

impl<K, H: SequenceIndex<K> + ?Sized> SimpleKeyWithHash<'_, K, H> {
    fn count_idx(&self) -> usize {
        let idx = self.hash.seq_idx(&self.key);
        self.idx.set(Some(idx));
        idx
    }

    pub fn idx(&self) -> usize {
        self.idx.get().unwrap_or_else(|| self.count_idx())
    }
}

impl<K: Clone, H: ?Sized> Clone for SimpleKeyWithHash<'_, K, H> {
    fn clone(&self) -> Self {
        Self {
            hash: self.hash,
            key: self.key.clone(),
            idx: Cell::new(self.idx.get()),
        }
    }
}

impl<K: PartialEq, H: ?Sized> PartialEq for SimpleKeyWithHash<'_, K, H> {
    fn eq(&self, that: &Self) -> bool {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(ptr::eq(self.hash, that.hash));
        self.key == that.key
    }
}

impl<K: Eq, H: ?Sized> Eq for SimpleKeyWithHash<'_, K, H> {}

impl<K, H: SequenceIndex<K> + ?Sized> IndexedKey for SimpleKeyWithHash<'_, K, H> {
    fn idx(&self) -> usize {
        SimpleKeyWithHash::idx(self)
    }
}

impl<K, H: ?Sized> Minimal for SimpleKeyWithHash<'_, K, H> {
    fn is_minimal(&self) -> bool {
        SimpleKeyWithHash::is_minimal(self)
    }
}

impl<K: Not<Output = K>, H: ?Sized> Not for SimpleKeyWithHash<'_, K, H> {
    type Output = Self;

    fn not(self) -> Self {
        Self::new(!self.key, self.hash)
    }
}

impl<K: Shl<u8, Output = K>, H: ?Sized> Shl<u8> for SimpleKeyWithHash<'_, K, H> {
    type Output = Self;

    fn shl(self, nucl: u8) -> Self {
        Self::new(self.key << nucl, self.hash)
    }
}

impl<K: Shr<u8, Output = K>, H: ?Sized> Shr<u8> for SimpleKeyWithHash<'_, K, H> {
    type Output = Self;

    fn shr(self, nucl: u8) -> Self {
        Self::new(self.key >> nucl, self.hash)
    }
}

impl<K: Clone + Shl<u8, Output = K>, H: ?Sized> ShlAssign<u8> for SimpleKeyWithHash<'_, K, H> {
    fn shl_assign(&mut self, nucl: u8) {
        self.set_key(self.key.clone() << nucl);
    }
}

impl<K: Clone + Shr<u8, Output = K>, H: ?Sized> ShrAssign<u8> for SimpleKeyWithHash<'_, K, H> {
    fn shr_assign(&mut self, nucl: u8) {
        self.set_key(self.key.clone() >> nucl);
    }
}

impl<K: fmt::Display, H: SequenceIndex<K> + ?Sized> fmt::Display for SimpleKeyWithHash<'_, K, H> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SKWH[{}, {}]", self.key, self.idx())
    }
}

pub struct InvertableKeyWithHash<'a, K, H: ?Sized> {
    hash: &'a H,
    key: K,
    cached: Cell<Option<(usize, bool)>>,
}

impl<'a, K, H: ?Sized> InvertableKeyWithHash<'a, K, H> {
    pub fn new(key: K, hash: &'a H) -> Self {
        Self {
            hash,
            key,
            cached: Cell::new(None),
        }
    }

    fn from_cached(key: K, hash: &'a H, is_minimal: bool, idx: usize) -> Self {
        Self {
            hash,
            key,
            cached: Cell::new(Some((idx, is_minimal))),
        }
    }

    pub fn key(&self) -> &K {
        &self.key
    }

    pub fn is_minimal(&self) -> bool
    where
        K: Minimal,
    {
        self.cached
            .get()
            .map_or_else(|| self.key.is_minimal(), |(_, is_minimal)| is_minimal)
    }

    pub fn ready(&self) -> bool {
        self.cached.get().is_some()
    }

    pub fn assign_from(&mut self, that: &Self)
    where
        K: Clone,
    {
        self.key.clone_from(&that.key);
        self.cached.set(that.cached.get());
    }

    pub fn get(&self, i: usize) -> u8
    where
        K: SequenceSource,
    {
        self.key.get(i)
    }
}

impl<K, H> InvertableKeyWithHash<'_, K, H>
where
    K: Clone + Minimal + Not<Output = K>,
    H: SequenceIndex<K> + ?Sized,
{
    fn count_idx(&self) -> usize {
        let is_minimal = self.key.is_minimal();
        let idx = if is_minimal {
            self.hash.seq_idx(&self.key)
        } else {
            self.hash.seq_idx(&!self.key.clone())
        };
        self.cached.set(Some((idx, is_minimal)));
        idx
    }

    pub fn idx(&self) -> usize {
        self.cached
            .get()
            .map_or_else(|| self.count_idx(), |(idx, _)| idx)
    }
}

impl<K: Clone, H: ?Sized> Clone for InvertableKeyWithHash<'_, K, H> {
    fn clone(&self) -> Self {
        Self {
            hash: self.hash,
            key: self.key.clone(),
            cached: Cell::new(self.cached.get()),
        }
    }
}

impl<K: PartialEq, H: ?Sized> PartialEq for InvertableKeyWithHash<'_, K, H> {
    fn eq(&self, that: &Self) -> bool {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(ptr::eq(self.hash, that.hash));
        self.key == that.key
    }
}

impl<K: Eq, H: ?Sized> Eq for InvertableKeyWithHash<'_, K, H> {}

impl<K, H> IndexedKey for InvertableKeyWithHash<'_, K, H>
where
    K: Clone + Minimal + Not<Output = K>,
    H: SequenceIndex<K> + ?Sized,
{
    fn idx(&self) -> usize {
        InvertableKeyWithHash::idx(self)
    }
}

impl<K: Minimal, H: ?Sized> Minimal for InvertableKeyWithHash<'_, K, H> {
    fn is_minimal(&self) -> bool {
        InvertableKeyWithHash::is_minimal(self)
    }
}

impl<K: Not<Output = K>, H: ?Sized> Not for InvertableKeyWithHash<'_, K, H> {
    type Output = Self;

    fn not(self) -> Self {
        if let Some((idx, is_minimal)) = self.cached.get() {
            return Self::from_cached(!self.key, self.hash, !is_minimal, idx);
        }
        Self::new(!self.key, self.hash)
    }
}

impl<K: Shl<u8, Output = K>, H: ?Sized> Shl<u8> for InvertableKeyWithHash<'_, K, H> {
    type Output = Self;

    fn shl(self, nucl: u8) -> Self {
        Self::new(self.key << nucl, self.hash)
    }
}

impl<K: Shr<u8, Output = K>, H: ?Sized> Shr<u8> for InvertableKeyWithHash<'_, K, H> {
    type Output = Self;

    fn shr(self, nucl: u8) -> Self {
        Self::new(self.key >> nucl, self.hash)
    }
}

impl<K: ShlAssign<u8>, H: ?Sized> ShlAssign<u8> for InvertableKeyWithHash<'_, K, H> {
    fn shl_assign(&mut self, nucl: u8) {
        self.key <<= nucl;
        self.cached.set(None);
    }
}

impl<K: ShrAssign<u8>, H: ?Sized> ShrAssign<u8> for InvertableKeyWithHash<'_, K, H> {
    fn shr_assign(&mut self, nucl: u8) {
        self.key >>= nucl;
        self.cached.set(None);
    }
}

impl<K, H> fmt::Display for InvertableKeyWithHash<'_, K, H>
where
    K: Clone + fmt::Display + Minimal + Not<Output = K>,
    H: SequenceIndex<K> + ?Sized,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "IKWH[{}", self.key)?;
        if self.ready() {
            write!(f, ", {}, {}]", u8::from(self.is_minimal()), self.idx())
        } else {
            write!(f, ", not ready]")
        }
    }
}

pub trait StoringTraits<'a, K, H: ?Sized + 'a> {
    type KeyWithHash;
}

impl<'a, K, H: ?Sized + 'a> StoringTraits<'a, K, H> for SimpleStoring {
    type KeyWithHash = SimpleKeyWithHash<'a, K, H>;
}

impl<'a, K, H: ?Sized + 'a> StoringTraits<'a, K, H> for InvertableStoring {
    type KeyWithHash = InvertableKeyWithHash<'a, K, H>;
}
