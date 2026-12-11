// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, Read, Seek, Write};
use std::ops::{Deref, DerefMut, Not, Shl, Shr};
use std::path::Path;
use std::slice::{ChunksExact, ChunksExactMut};

use bytemuck::cast_slice_mut;

use super::perfect_hash_map::{InvertableMapKey, PerfectHashMap, SimpleMapKey};
use super::storing_traits::{IndexedKey, InvertableStoring, Minimal, SimpleStoring};
use crate::common::io::binary::Serializer;
use crate::common::io::kmers::kmer_iterator::{
    RawKmerIterator, RawKmerWord, make_raw_kmer_iterators, read_owned_kmer_iterators,
};
use crate::common::io::kmers::mmapped_reader::MmappedRecordArrayReader;
use crate::common::kmer_index::kmer_mph::boophf::Boophf;
use crate::common::kmer_index::kmer_mph::kmer_index::MphfBackend;
use crate::common::kmer_index::kmer_mph::kmer_index_builder::KmerDiskStorage;
use crate::common::kmer_index::kmer_mph::kmer_index_traits::{
    KmerIndexTraits, RawCreate, RawEqualTo,
};
use crate::common::sequence::seq::SeqWord;
use crate::common::utils::filesystem::temporary::TmpFile;

enum StoredKmers<T: SeqWord> {
    Owned(Vec<T>),
    Archive(MmappedRecordArrayReader<T>),
}

impl<T: SeqWord> StoredKmers<T> {
    fn words(&self) -> &[T] {
        match self {
            Self::Owned(words) => words,
            Self::Archive(reader) => reader.data(),
        }
    }

    fn words_mut(&mut self) -> io::Result<&mut [T]> {
        if let Self::Archive(reader) = self {
            let mut words = Vec::new();
            words
                .try_reserve_exact(reader.data().len())
                .map_err(io::Error::other)?;
            words.extend_from_slice(reader.data());
            *self = Self::Owned(words);
        }
        let Self::Owned(words) = self else {
            unreachable!()
        };
        Ok(words)
    }
}

/// Stores the actual packed key at each MPH index for membership checks.
pub struct KeyStoringMap<K: RawKmerWord, V, M = Boophf, S = SimpleStoring> {
    base: PerfectHashMap<K, V, M, S>,
    kmers: Option<StoredKmers<K::Word>>,
}

impl<K: RawKmerWord, V, M, S> KeyStoringMap<K, V, M, S> {
    pub fn new(k: u32) -> Self {
        Self {
            base: PerfectHashMap::new(k),
            kmers: None,
        }
    }

    pub fn base(&self) -> &PerfectHashMap<K, V, M, S> {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut PerfectHashMap<K, V, M, S> {
        &mut self.base
    }

    pub fn clear(&mut self) {
        self.base.clear();
        self.kmers = None;
    }

    /// Iterates raw packed records in MPH order.
    pub fn kmer_iter(&self) -> io::Result<ChunksExact<'_, K::Word>> {
        Ok(self.kmer_words()?.chunks_exact(self.record_width()))
    }

    pub fn kmer_iter_mut(&mut self) -> io::Result<ChunksExactMut<'_, K::Word>> {
        let width = self.record_width();
        let kmers = self.kmers.as_mut().ok_or_else(missing_keys)?;
        Ok(kmers.words_mut()?.chunks_exact_mut(width))
    }

    fn record_width(&self) -> usize {
        K::word_count(self.base.k() as usize)
    }

    fn kmer_words(&self) -> io::Result<&[K::Word]> {
        self.kmers
            .as_ref()
            .map(StoredKmers::words)
            .ok_or_else(missing_keys)
    }

    fn record_for(&self, kwh: &(impl IndexedKey + ?Sized)) -> Option<&[K::Word]> {
        if !self.base.valid(kwh) {
            return None;
        }
        self.kmer_iter().ok()?.nth(kwh.idx())
    }

    pub fn true_kmer(&self, kwh: &(impl IndexedKey + ?Sized)) -> io::Result<K> {
        let record = self.record_for(kwh).ok_or_else(|| {
            io::Error::new(io::ErrorKind::NotFound, "k-mer index has no stored record")
        })?;
        Ok(RawCreate::create_const(self.base.k(), record))
    }
}

impl<K: RawKmerWord, V, M: MphfBackend, S> KeyStoringMap<K, V, M, S> {
    /// Reads the merged records and arranges them in MPH order. The original
    /// file stays in disk order so it can also feed a key-iterating map.
    pub fn install_kmers_file(&mut self, file: TmpFile) -> io::Result<()> {
        self.kmers = Some(StoredKmers::Owned(self.sort_unique_kmers(file.path())?));
        Ok(())
    }

    pub fn install_from_storage(&mut self, storage: &KmerDiskStorage<K>) -> io::Result<()> {
        if self.base.k() != storage.k() {
            return Err(invalid_data("k-mer lengths in the map and storage differ"));
        }
        self.install_kmers_file(storage.final_kmers()?)
    }

    fn sort_unique_kmers(&self, path: &Path) -> io::Result<Vec<K::Word>> {
        let width = self.record_width();
        if width == 0 {
            return Err(invalid_data("invalid packed k-mer width"));
        }
        let count = self.base.index_wrapper().index().size();
        let word_count = count
            .checked_mul(width)
            .ok_or_else(|| invalid_data("stored k-mer array is too large"))?;
        let byte_count = word_count
            .checked_mul(size_of::<K::Word>())
            .ok_or_else(|| invalid_data("stored k-mer array is too large"))?;
        let mut file = File::open(path)?;
        if file.metadata()?.len() != byte_count as u64 {
            return Err(invalid_data("stored k-mer count does not match the index"));
        }
        let mut words = Vec::new();
        words
            .try_reserve_exact(word_count)
            .map_err(io::Error::other)?;
        words.resize(word_count, K::Word::ZERO);
        file.read_exact(cast_slice_mut(&mut words))?;

        for current in 0..count {
            let start = current * width;
            let mut target = self.base.raw_seq_idx(&words[start..start + width]);
            while target != current {
                if target < current || target >= count {
                    return Err(invalid_data("stored k-mers do not map to distinct indices"));
                }
                let (before, after) = words.split_at_mut(target * width);
                before[start..start + width].swap_with_slice(&mut after[..width]);
                let displaced = self.base.raw_seq_idx(&words[start..start + width]);
                if displaced == target {
                    return Err(invalid_data("stored k-mers do not map to distinct indices"));
                }
                target = displaced;
            }
        }
        Ok(words)
    }
}

impl<K: RawKmerWord, V: Serializer, M: MphfBackend, S> KeyStoringMap<K, V, M, S> {
    pub(crate) fn bin_write_kmers(&self, writer: &mut (impl Write + Seek)) -> io::Result<()> {
        KmerIndexTraits::<K>::raw_serialize_words(writer, self.kmer_words()?, self.record_width())
    }

    pub(crate) fn bin_read_kmers(
        reader: &mut (impl Read + Seek),
        file_name: &Path,
    ) -> io::Result<MmappedRecordArrayReader<K::Word>> {
        KmerIndexTraits::<K>::raw_deserialize(reader, file_name)
    }

    pub fn bin_write(&self, writer: &mut (impl Write + Seek)) -> io::Result<()> {
        self.kmer_words()?;
        self.base.write(writer)?;
        self.bin_write_kmers(writer)
    }

    pub fn bin_read(
        &mut self,
        reader: &mut (impl Read + Seek),
        file_name: &Path,
    ) -> io::Result<()> {
        let base: PerfectHashMap<K, V, M, S> = PerfectHashMap::read(reader)?;
        let kmers = Self::bin_read_kmers(reader, file_name)?;
        self.replace_from_archive(base, kmers)
    }

    /// # Safety
    /// The file must remain immutable and untruncated while the stored map or
    /// any slice borrowed from it exists.
    pub unsafe fn bin_read_mapped(
        &mut self,
        reader: &mut (impl Read + Seek),
        file_name: &Path,
    ) -> io::Result<()> {
        let base: PerfectHashMap<K, V, M, S> = PerfectHashMap::read(reader)?;
        // SAFETY: The caller guarantees that the mapped file stays immutable.
        let kmers = unsafe { KmerIndexTraits::<K>::raw_deserialize_mapped(reader, file_name) }?;
        self.replace_from_archive(base, kmers)
    }

    pub(crate) fn replace_from_archive(
        &mut self,
        base: PerfectHashMap<K, V, M, S>,
        kmers: MmappedRecordArrayReader<K::Word>,
    ) -> io::Result<()> {
        if kmers.elcnt() != K::word_count(base.k() as usize)
            || kmers.size() != base.index_wrapper().index().size()
        {
            return Err(invalid_data(
                "archived k-mer records do not match the index",
            ));
        }
        self.base = base;
        self.kmers = Some(StoredKmers::Archive(kmers));
        Ok(())
    }
}

macro_rules! impl_edge_queries {
    ($key:ident) => {
        pub fn next_edge_count(&self, kwh: &$key<'_, K, M>) -> u32
        where
            K: Clone + Shl<u8, Output = K>,
        {
            let mut count = 0;
            for c in 0..4 {
                if self.valid(&(kwh.clone() << c)) {
                    count += 1;
                }
            }
            count
        }

        pub fn next_edge(&self, kwh: &$key<'_, K, M>) -> io::Result<$key<'_, K, M>>
        where
            K: Clone + Shl<u8, Output = K>,
        {
            for c in 0..4 {
                if self.valid(&(kwh.clone() << c)) {
                    // Keep the upstream workaround for long sequences.
                    return Ok(self.base.construct_kwh(self.true_kmer(kwh)?));
                }
            }
            Err(io::Error::new(
                io::ErrorKind::NotFound,
                "could not find requested edge",
            ))
        }

        pub fn rival_edge_count(&self, kwh: &$key<'_, K, M>) -> u32
        where
            K: Clone + Shl<u8, Output = K> + Shr<u8, Output = K>,
        {
            let next = kwh.clone() << b'A';
            let mut count = 0;
            for c in 0..4 {
                if self.valid(&(next.clone() >> c)) {
                    count += 1;
                }
            }
            count
        }
    };
}

impl<K: RawKmerWord, V, M: MphfBackend> KeyStoringMap<K, V, M, SimpleStoring> {
    pub fn valid(&self, kwh: &SimpleMapKey<'_, K, M>) -> bool
    where
        K: Clone,
    {
        self.record_for(kwh)
            .is_some_and(|record| RawEqualTo::equal(&kwh.key(), record))
    }

    impl_edge_queries!(SimpleMapKey);
}

impl<K, V, M> KeyStoringMap<K, V, M, InvertableStoring>
where
    K: RawKmerWord + Clone + Minimal + Not<Output = K>,
    M: MphfBackend,
{
    pub fn valid(&self, kwh: &InvertableMapKey<'_, K, M>) -> bool {
        let Some(record) = self.record_for(kwh) else {
            return false;
        };
        if !kwh.is_minimal() {
            RawEqualTo::equal(&!kwh.key().clone(), record)
        } else {
            RawEqualTo::equal(kwh.key(), record)
        }
    }

    impl_edge_queries!(InvertableMapKey);
}

impl<K: RawKmerWord, V, M, S> Deref for KeyStoringMap<K, V, M, S> {
    type Target = PerfectHashMap<K, V, M, S>;

    fn deref(&self) -> &Self::Target {
        self.base()
    }
}

impl<K: RawKmerWord, V, M, S> DerefMut for KeyStoringMap<K, V, M, S> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.base_mut()
    }
}

/// Retains the merged key file in disk order for streaming over its records.
pub struct KeyIteratingMap<K, V, M = Boophf, S = SimpleStoring> {
    base: PerfectHashMap<K, V, M, S>,
    kmers: Option<TmpFile>,
}

impl<K, V, M, S> KeyIteratingMap<K, V, M, S> {
    pub fn new(k: u32) -> Self {
        Self {
            base: PerfectHashMap::new(k),
            kmers: None,
        }
    }

    pub fn base(&self) -> &PerfectHashMap<K, V, M, S> {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut PerfectHashMap<K, V, M, S> {
        &mut self.base
    }

    pub fn install_kmers_file(&mut self, file: TmpFile) {
        self.kmers = Some(file);
    }

    pub fn install_from_storage(&mut self, storage: &KmerDiskStorage<K>) -> io::Result<()> {
        if self.base.k() != storage.k() {
            return Err(invalid_data("k-mer lengths in the map and storage differ"));
        }
        self.install_kmers_file(storage.final_kmers()?);
        Ok(())
    }

    fn key_path(&self) -> io::Result<&Path> {
        self.kmers
            .as_ref()
            .map(TmpFile::path)
            .ok_or_else(missing_keys)
    }
}

impl<K: RawKmerWord, V, M, S> KeyIteratingMap<K, V, M, S> {
    pub fn kmer_begin(&self) -> io::Result<RawKmerIterator<K>> {
        self.kmer_begin_parts(1)?
            .pop()
            .ok_or_else(|| invalid_data("missing k-mer range"))
    }

    pub fn kmer_begin_parts(&self, parts: usize) -> io::Result<Vec<RawKmerIterator<K>>> {
        read_owned_kmer_iterators::<K>(self.key_path()?, self.base.k() as usize, parts)
    }

    /// # Safety
    /// The key file must stay unmodified and untruncated while any returned
    /// reader or its borrowed records exists.
    pub unsafe fn kmer_begin_parts_mapped(
        &self,
        parts: usize,
    ) -> io::Result<Vec<RawKmerIterator<K>>> {
        // SAFETY: The caller guarantees immutability for each returned range.
        unsafe { make_raw_kmer_iterators::<K>(self.key_path()?, self.base.k() as usize, parts) }
    }
}

impl<K, V, M, S> Deref for KeyIteratingMap<K, V, M, S> {
    type Target = PerfectHashMap<K, V, M, S>;

    fn deref(&self) -> &Self::Target {
        self.base()
    }
}

impl<K, V, M, S> DerefMut for KeyIteratingMap<K, V, M, S> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.base_mut()
    }
}

fn invalid_data(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn missing_keys() -> io::Error {
    io::Error::new(
        io::ErrorKind::NotConnected,
        "k-mer index has no key storage",
    )
}
