// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::marker::PhantomData;
use std::mem::size_of_val;
use std::slice::{Iter, IterMut};
use std::sync::Arc;
use std::sync::atomic::AtomicU32;

use bytemuck::{Pod, cast_slice, cast_slice_mut};

use crate::common::io::binary::Serializer;
use crate::common::kmer_index::kmer_mph::boophf::Boophf;
use crate::common::kmer_index::kmer_mph::kmer_index::{INVALID_IDX, KmerIndex, MphfBackend};
use crate::common::kmer_index::kmer_mph::kmer_index_traits::RawKmer;

use super::key_with_hash::{InvertableKeyWithHash, SimpleKeyWithHash};
use super::storing_traits::{Conjugate, IndexedKey, InvertableStoring, Minimal, SimpleStoring};

pub type SimpleMapKey<'a, K, M = Boophf> = SimpleKeyWithHash<'a, K, KmerIndex<K, M>>;
pub type InvertableMapKey<'a, K, M = Boophf> = InvertableKeyWithHash<'a, K, KmerIndex<K, M>>;

/// Shares a built, immutable segmented index between independent value stores.
pub struct IndexWrapper<K, M = Boophf> {
    index: Arc<KmerIndex<K, M>>,
    k: u32,
}

impl<K, M> IndexWrapper<K, M> {
    pub fn new(k: u32) -> Self {
        Self::with_index(k, KmerIndex::new())
    }

    pub fn with_index(k: u32, index: impl Into<Arc<KmerIndex<K, M>>>) -> Self {
        Self {
            index: index.into(),
            k,
        }
    }

    pub fn clear(&mut self) {
        if let Some(index) = Arc::get_mut(&mut self.index) {
            index.clear();
        } else {
            self.index = Arc::new(KmerIndex::new());
        }
    }

    pub fn k(&self) -> u32 {
        self.k
    }

    pub fn valid(&self, index: usize) -> bool {
        index != INVALID_IDX && index < self.index.size()
    }

    pub fn index(&self) -> &KmerIndex<K, M> {
        &self.index
    }

    pub fn shared_index(&self) -> Arc<KmerIndex<K, M>> {
        Arc::clone(&self.index)
    }

    pub fn construct_simple_kwh(&self, key: K) -> SimpleMapKey<'_, K, M> {
        SimpleKeyWithHash::new(key, self.index())
    }

    pub fn construct_invertable_kwh(&self, key: K) -> InvertableMapKey<'_, K, M> {
        InvertableKeyWithHash::new(key, self.index())
    }
}

impl<K: RawKmer, M: MphfBackend> IndexWrapper<K, M> {
    pub fn raw_seq_idx(&self, words: &[K::Word]) -> usize {
        self.index.raw_seq_idx(words)
    }
}

impl<K, M: MphfBackend> Serializer for IndexWrapper<K, M> {
    fn write<W: Write + ?Sized>(&self, mut writer: &mut W) -> io::Result<()> {
        self.k.write(writer)?;
        self.index.serialize(&mut writer)
    }

    fn read<R: Read + ?Sized>(mut reader: &mut R) -> io::Result<Self> {
        let k = u32::read(reader)?;
        let mut index = KmerIndex::new();
        index.deserialize(&mut reader)?;
        Ok(Self::with_index(k, index))
    }
}

pub struct PerfectHashMap<K, V, M = Boophf, S = SimpleStoring> {
    base: IndexWrapper<K, M>,
    data: Vec<V>,
    storing: PhantomData<S>,
}

impl<K, V, M, S> PerfectHashMap<K, V, M, S> {
    pub fn new(k: u32) -> Self {
        Self {
            base: IndexWrapper::new(k),
            data: Vec::new(),
            storing: PhantomData,
        }
    }

    pub fn with_index(k: u32, index: impl Into<Arc<KmerIndex<K, M>>>) -> Self
    where
        V: Default,
    {
        let base = IndexWrapper::with_index(k, index);
        let mut result = Self {
            base,
            data: Vec::new(),
            storing: PhantomData,
        };
        result.resize(result.base.index().size());
        result
    }

    pub fn install_index(&mut self, index: impl Into<Arc<KmerIndex<K, M>>>)
    where
        V: Default,
    {
        let index = index.into();
        self.resize(index.size());
        self.base.index = index;
    }

    pub fn k(&self) -> u32 {
        self.base.k()
    }

    pub fn index_wrapper(&self) -> &IndexWrapper<K, M> {
        &self.base
    }

    pub fn shared_index(&self) -> Arc<KmerIndex<K, M>> {
        self.base.shared_index()
    }

    pub fn valid(&self, key: &(impl IndexedKey + ?Sized)) -> bool {
        self.base.valid(key.idx())
    }

    pub fn get_raw_value_reference(&self, key: &(impl IndexedKey + ?Sized)) -> &V {
        &self.data[key.idx()]
    }

    pub fn get_raw_value_reference_mut(&mut self, key: &(impl IndexedKey + ?Sized)) -> &mut V {
        &mut self.data[key.idx()]
    }

    pub fn clear(&mut self) {
        self.base.clear();
        self.data.clear();
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn value_iter(&self) -> Iter<'_, V> {
        self.data.iter()
    }

    pub fn value_iter_mut(&mut self) -> IterMut<'_, V> {
        self.data.iter_mut()
    }

    pub fn values(&self) -> &[V] {
        &self.data
    }

    pub fn values_mut(&mut self) -> &mut [V] {
        &mut self.data
    }

    /// Separates key construction from value mutation during a build.
    pub fn split_mut(&mut self) -> (&IndexWrapper<K, M>, &mut [V]) {
        (&self.base, &mut self.data)
    }

    fn resize(&mut self, size: usize)
    where
        V: Default,
    {
        self.data.resize_with(size, V::default);
    }

    pub fn raw_size(&self) -> usize {
        size_of_val(self.values())
    }

    pub fn raw_data(&self) -> &[u8]
    where
        V: Pod,
    {
        cast_slice(self.values())
    }

    pub fn raw_data_mut(&mut self) -> &mut [u8]
    where
        V: Pod,
    {
        cast_slice_mut(self.values_mut())
    }
}

impl<K: RawKmer, V, M: MphfBackend, S> PerfectHashMap<K, V, M, S> {
    pub fn raw_seq_idx(&self, words: &[K::Word]) -> usize {
        self.base.raw_seq_idx(words)
    }
}

impl<K, M, S> PerfectHashMap<K, u32, M, S> {
    /// Grants scoped workers atomic access while withholding non-atomic access.
    pub fn split_atomic_values(&mut self) -> (&IndexWrapper<K, M>, &[AtomicU32]) {
        (&self.base, AtomicU32::from_mut_slice(&mut self.data))
    }
}

impl<K: RawKmer, V, M: MphfBackend> PerfectHashMap<K, V, M, SimpleStoring> {
    pub fn construct_kwh(&self, key: K) -> SimpleMapKey<'_, K, M> {
        self.base.construct_simple_kwh(key)
    }

    pub fn get_value(&self, key: &SimpleMapKey<'_, K, M>) -> V
    where
        V: Clone,
    {
        SimpleStoring::get_value(&self.data, key)
    }

    pub fn put_value(&mut self, key: &SimpleMapKey<'_, K, M>, value: &V)
    where
        V: Clone,
    {
        SimpleStoring::set_value(&mut self.data, key, value);
    }
}

impl<K, V, M> PerfectHashMap<K, V, M, InvertableStoring>
where
    K: RawKmer + Clone + Minimal + std::ops::Not<Output = K>,
    M: MphfBackend,
{
    pub fn construct_kwh(&self, key: K) -> InvertableMapKey<'_, K, M> {
        self.base.construct_invertable_kwh(key)
    }

    pub fn get_value<'k>(&self, key: &InvertableMapKey<'k, K, M>) -> V
    where
        V: Clone + Conjugate<InvertableMapKey<'k, K, M>>,
    {
        InvertableStoring::get_value(&self.data, key)
    }

    pub fn get_value_with<'k>(
        &self,
        key: &InvertableMapKey<'k, K, M>,
        inverter: impl FnOnce(&V, &InvertableMapKey<'k, K, M>) -> V,
    ) -> V
    where
        V: Clone,
    {
        InvertableStoring::get_value_with(&self.data, key, inverter)
    }

    pub fn put_value<'k>(&mut self, key: &InvertableMapKey<'k, K, M>, value: &V)
    where
        V: Clone + Conjugate<InvertableMapKey<'k, K, M>>,
    {
        InvertableStoring::set_value(&mut self.data, key, value);
    }

    pub fn put_value_with<'k>(
        &mut self,
        key: &InvertableMapKey<'k, K, M>,
        value: &V,
        inverter: impl FnOnce(&V, &InvertableMapKey<'k, K, M>) -> V,
    ) where
        V: Clone,
    {
        InvertableStoring::set_value_with(&mut self.data, key, value, inverter);
    }
}

impl<K, V: Serializer, M: MphfBackend, S> Serializer for PerfectHashMap<K, V, M, S> {
    fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        self.data.write(writer)?;
        self.base.write(writer)
    }

    fn read<R: Read + ?Sized>(reader: &mut R) -> io::Result<Self> {
        let data = Vec::read(reader)?;
        let base: IndexWrapper<K, M> = IndexWrapper::read(reader)?;
        if data.len() != base.index().size() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "perfect hash map value count does not match the index",
            ));
        }
        Ok(Self {
            base,
            data,
            storing: PhantomData,
        })
    }
}
