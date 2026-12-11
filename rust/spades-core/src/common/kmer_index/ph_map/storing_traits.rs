// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::marker::PhantomData;

use crate::common::sequence::rtseq::RuntimeSeq;
use crate::common::sequence::seq::SeqWord;

pub trait IndexedKey {
    fn idx(&self) -> usize;
}

pub trait Minimal {
    fn is_minimal(&self) -> bool;
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Minimal for RuntimeSeq<MAX_N, WORDS, T> {
    fn is_minimal(&self) -> bool {
        RuntimeSeq::is_minimal(self)
    }
}

pub trait Conjugate<K: ?Sized> {
    fn conjugate(&self, key: &K) -> Self;
}

pub struct SimpleStoring;

impl SimpleStoring {
    pub fn get_value<K: IndexedKey + ?Sized, V: Clone>(values: &[V], key: &K) -> V {
        values[key.idx()].clone()
    }

    pub fn set_value<K: IndexedKey + ?Sized, V: Clone>(values: &mut [V], key: &K, value: &V) {
        values[key.idx()] = value.clone();
    }

    pub const fn is_invertable() -> bool {
        false
    }
}

/// Matches C++ InvertableStoring::default_inverter.
pub struct DefaultInverter;

impl DefaultInverter {
    pub fn invert<K: ?Sized, V: Conjugate<K>>(v: &V, key: &K) -> V {
        v.conjugate(key)
    }
}

/// Matches C++ InvertableStoring::trivial_inverter.
pub struct TrivialInverter;

impl TrivialInverter {
    pub fn invert<K: ?Sized, V: Clone>(v: &V, _key: &K) -> V {
        v.clone()
    }
}

pub struct InvertableStoring;

impl InvertableStoring {
    pub fn get_value<K: IndexedKey + Minimal + ?Sized, V: Clone + Conjugate<K>>(
        values: &[V],
        key: &K,
    ) -> V {
        Self::get_value_with(values, key, DefaultInverter::invert)
    }

    pub fn get_value_with<K: IndexedKey + Minimal + ?Sized, V: Clone>(
        values: &[V],
        key: &K,
        inverter: impl FnOnce(&V, &K) -> V,
    ) -> V {
        let value = &values[key.idx()];
        if key.is_minimal() {
            value.clone()
        } else {
            inverter(value, key)
        }
    }

    pub fn set_value<K: IndexedKey + Minimal + ?Sized, V: Clone + Conjugate<K>>(
        values: &mut [V],
        key: &K,
        value: &V,
    ) {
        Self::set_value_with(values, key, value, DefaultInverter::invert);
    }

    pub fn set_value_with<K: IndexedKey + Minimal + ?Sized, V: Clone>(
        values: &mut [V],
        key: &K,
        value: &V,
        inverter: impl FnOnce(&V, &K) -> V,
    ) {
        let index = key.idx();
        debug_assert!(index < values.len());
        values[index] = if key.is_minimal() {
            value.clone()
        } else {
            inverter(value, key)
        };
    }

    pub const fn is_invertable() -> bool {
        true
    }
}

pub type DefaultStoring = InvertableStoring;

pub struct StoringTypeFilter<S>(PhantomData<fn() -> S>);

impl<S> Default for StoringTypeFilter<S> {
    fn default() -> Self {
        Self(PhantomData)
    }
}

impl StoringTypeFilter<SimpleStoring> {
    pub const fn accepts<K: ?Sized>(&self, _kmer: &K) -> bool {
        true
    }

    pub const fn filter<K: ?Sized>(_kmer: &K) -> bool {
        true
    }
}

impl StoringTypeFilter<InvertableStoring> {
    pub fn accepts<K: Minimal + ?Sized>(&self, kmer: &K) -> bool {
        Self::filter(kmer)
    }

    pub fn filter<K: Minimal + ?Sized>(kmer: &K) -> bool {
        kmer.is_minimal()
    }
}
