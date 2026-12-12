// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{fmt, io, thread};

use super::inout_mask::InOutMask;
use crate::common::io::kmers::kmer_iterator::{
    RawKmerIterator, make_raw_kmer_iterators, read_owned_kmer_iterators,
    read_owned_kmer_iterators_partition,
};
use crate::common::kmer_index::kmer_mph::kmer_index::{KmerIndex, MphfBackend};
use crate::common::kmer_index::ph_map::key_with_hash::InvertableKeyWithHash;
use crate::common::kmer_index::ph_map::storing_traits::InvertableStoring;
use crate::common::sequence::{rtseq::RtSeq, sequence::Sequence};
use crate::common::utils::filesystem::temporary::TmpFile;

pub struct SlimKmerIndexTraits;

impl SlimKmerIndexTraits {
    pub fn raw_serialize() -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "cannot save extension index",
        ))
    }

    pub fn raw_deserialize() -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "cannot load extension index",
        ))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AbstractDeEdge<K> {
    pub start: K,
    pub end: K,
}

impl<K> AbstractDeEdge<K> {
    pub fn new(start: K, end: K) -> Self {
        Self { start, end }
    }
}

impl<K: fmt::Display> fmt::Display for AbstractDeEdge<K> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "DeEdge[{}, {}]", self.start, self.end)
    }
}

pub type KeyWithHash<'a, M> = InvertableKeyWithHash<'a, RtSeq, KmerIndex<RtSeq, M>>;
pub type DeEdge<'a, M> = AbstractDeEdge<KeyWithHash<'a, M>>;

pub struct DeBruijnExtensionIndex<M> {
    k: usize,
    index: KmerIndex<RtSeq, M>,
    values: Vec<InOutMask>,
    keys: TmpFile,
    file_backed: bool,
}

impl<M: MphfBackend> DeBruijnExtensionIndex<M> {
    pub fn new(k: usize, index: KmerIndex<RtSeq, M>, keys: TmpFile) -> io::Result<Self> {
        Self::from_parts(k, index, keys, false)
    }

    /// # Safety
    /// The key file must stay immutable while this index or any of its
    /// key readers exist.
    pub unsafe fn new_file_backed(
        k: usize,
        index: KmerIndex<RtSeq, M>,
        keys: TmpFile,
    ) -> io::Result<Self> {
        Self::from_parts(k, index, keys, true)
    }

    fn from_parts(
        k: usize,
        index: KmerIndex<RtSeq, M>,
        keys: TmpFile,
        file_backed: bool,
    ) -> io::Result<Self> {
        if k == 0 || k >= RtSeq::MAX_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid extension index k-mer size",
            ));
        }
        let mut values = Vec::new();
        values
            .try_reserve_exact(index.size())
            .map_err(io::Error::other)?;
        values.resize_with(index.size(), InOutMask::default);
        Ok(Self {
            k,
            index,
            values,
            keys,
            file_backed,
        })
    }

    pub fn k(&self) -> usize {
        self.k
    }
    pub fn size(&self) -> usize {
        self.values.len()
    }
    pub fn raw_size(&self) -> usize {
        self.values.len()
    }
    pub fn raw_data(&self) -> &[InOutMask] {
        &self.values
    }

    pub fn kmer_readers(&self, count: usize) -> io::Result<Vec<RawKmerIterator<RtSeq>>> {
        if self.file_backed {
            // SAFETY: Established by the file-backed constructor for this key file.
            unsafe { make_raw_kmer_iterators::<RtSeq>(self.keys.path(), self.k, count) }
        } else {
            read_owned_kmer_iterators::<RtSeq>(self.keys.path(), self.k, count)
        }
    }

    pub fn kmer_readers_partition(
        &self,
        count: usize,
        partition: usize,
        partitions: usize,
    ) -> io::Result<Vec<RawKmerIterator<RtSeq>>> {
        read_owned_kmer_iterators_partition::<RtSeq>(
            self.keys.path(),
            self.k,
            count,
            partition,
            partitions,
        )
    }

    pub fn construct_kwh(&self, key: RtSeq) -> KeyWithHash<'_, M> {
        InvertableKeyWithHash::new(key, &self.index)
    }

    pub fn get_raw_value_reference(&self, key: &KeyWithHash<'_, M>) -> &InOutMask {
        &self.values[key.idx()]
    }

    pub fn get_value(&self, key: &KeyWithHash<'_, M>) -> InOutMask {
        InvertableStoring::get_value(&self.values, key)
    }

    pub fn or_raw(&mut self, values: &[u8]) {
        assert_eq!(self.values.len(), values.len());
        for (value, &byte) in self.values.iter_mut().zip(values) {
            *value |= InOutMask::new(byte);
        }
    }

    pub fn or_index(&mut self, index: &Self) {
        assert_eq!(self.values.len(), index.values.len());
        for (value, other) in self.values.iter_mut().zip(&index.values) {
            *value |= other.clone();
        }
    }

    pub fn and_raw(&mut self, values: &[u8]) {
        assert_eq!(self.values.len(), values.len());
        for (value, &byte) in self.values.iter_mut().zip(values) {
            *value &= InOutMask::new(byte);
        }
    }

    pub fn and_index(&mut self, index: &Self) {
        assert_eq!(self.values.len(), index.values.len());
        for (value, other) in self.values.iter_mut().zip(&index.values) {
            *value &= other.clone();
        }
    }

    pub fn add_outgoing(&self, key: &KeyWithHash<'_, M>, nucl: u8) {
        self.get_raw_value_reference(key)
            .add_outgoing(nucl, key.is_minimal());
    }

    pub fn add_incoming(&self, key: &KeyWithHash<'_, M>, nucl: u8) {
        self.get_raw_value_reference(key)
            .add_incoming(nucl, key.is_minimal());
    }

    pub fn delete_outgoing(&self, key: &KeyWithHash<'_, M>, nucl: u8) {
        self.get_raw_value_reference(key)
            .delete_outgoing(nucl, key.is_minimal());
    }

    pub fn delete_incoming(&self, key: &KeyWithHash<'_, M>, nucl: u8) {
        self.get_raw_value_reference(key)
            .delete_incoming(nucl, key.is_minimal());
    }

    pub fn isolate_vertex(&self, key: &KeyWithHash<'_, M>) {
        self.get_raw_value_reference(key).isolate_vertex();
    }

    pub fn remove_sequence(&self, sequence: &Sequence) {
        let mut key = self.construct_kwh(RtSeq::from_sequence(self.k, sequence, 0));
        self.isolate_vertex(&key);
        for pos in self.k..sequence.size() {
            key <<= sequence.get(pos);
            self.isolate_vertex(&key);
        }
    }

    pub fn remove_sequences(&self, sequences: &[Sequence]) {
        for sequence in sequences {
            // The reverse complement visits the same canonical mask slots.
            self.remove_sequence(sequence);
        }
    }

    pub(crate) fn remove_sequences_with_threads(
        &self,
        sequences: &[Sequence],
        nthreads: usize,
    ) -> io::Result<()>
    where
        M: Sync,
    {
        if nthreads <= 1 || sequences.len() <= 1 {
            self.remove_sequences(sequences);
            return Ok(());
        }

        let chunk_size = sequences.len().div_ceil(nthreads);
        thread::scope(|scope| {
            let mut workers = Vec::new();
            for chunk in sequences.chunks(chunk_size) {
                // Overlapping endpoints only cause repeated atomic stores of zero.
                workers.push(thread::Builder::new().spawn_scoped(scope, move || {
                    self.remove_sequences(chunk);
                })?);
            }
            for worker in workers {
                worker
                    .join()
                    .map_err(|_| io::Error::other("extension mask clearing worker panicked"))?;
            }
            Ok(())
        })
    }

    pub fn check_outgoing(&self, key: &KeyWithHash<'_, M>, nucl: u8) -> bool {
        self.get_value(key).check_outgoing(nucl)
    }

    pub fn get_outgoing<'a>(&self, key: &KeyWithHash<'a, M>, nucl: u8) -> KeyWithHash<'a, M> {
        key.clone() << nucl
    }

    pub fn check_incoming(&self, key: &KeyWithHash<'_, M>, nucl: u8) -> bool {
        self.get_value(key).check_incoming(nucl)
    }

    pub fn get_incoming<'a>(&self, key: &KeyWithHash<'a, M>, nucl: u8) -> KeyWithHash<'a, M> {
        key.clone() >> nucl
    }

    pub fn is_dead_end(&self, key: &KeyWithHash<'_, M>) -> bool {
        self.get_value(key).is_dead_end()
    }
    pub fn is_dead_start(&self, key: &KeyWithHash<'_, M>) -> bool {
        self.get_value(key).is_dead_start()
    }
    pub fn is_junction(&self, key: &KeyWithHash<'_, M>) -> bool {
        self.get_value(key).is_junction()
    }
    pub fn check_unique_outgoing(&self, key: &KeyWithHash<'_, M>) -> bool {
        self.get_value(key).check_unique_outgoing()
    }
    pub fn check_unique_incoming(&self, key: &KeyWithHash<'_, M>) -> bool {
        self.get_value(key).check_unique_incoming()
    }

    pub fn get_unique_outgoing<'a>(&self, key: &KeyWithHash<'a, M>) -> KeyWithHash<'a, M> {
        self.get_outgoing(key, self.get_value(key).get_unique_outgoing())
    }

    pub fn get_unique_incoming<'a>(&self, key: &KeyWithHash<'a, M>) -> KeyWithHash<'a, M> {
        self.get_incoming(key, self.get_value(key).get_unique_incoming())
    }

    pub fn outgoing_edge_count(&self, key: &KeyWithHash<'_, M>) -> usize {
        self.get_value(key).outgoing_edge_count()
    }
    pub fn incoming_edge_count(&self, key: &KeyWithHash<'_, M>) -> usize {
        self.get_value(key).incoming_edge_count()
    }
}
