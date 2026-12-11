// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Seek, SeekFrom, Write};
use std::marker::PhantomData;
use std::path::Path;

use bytemuck::cast_slice;

use super::kmer_buckets::HashKmer;
use crate::common::io::binary::NativeValue;
use crate::common::io::kmers::mmapped_reader::{MmappedRecordArrayReader, get_page_size};
use crate::common::sequence::rtseq::RuntimeSeq;
use crate::common::sequence::seq::{Seq, SeqWord};
use crate::common::utils::filesystem::temporary::TmpFile;

pub type ResultFile = TmpFile;

pub trait RawKmer: HashKmer {
    fn raw_words(&self) -> &[Self::Word];
    fn from_raw(k: u32, data: &[Self::Word]) -> Self;
}

impl<const N: usize, const WORDS: usize, T: SeqWord> RawKmer for Seq<N, WORDS, T> {
    fn raw_words(&self) -> &[T] {
        &self.data()[..self.data_size()]
    }

    fn from_raw(k: u32, data: &[T]) -> Self {
        Self::from_const_data(k, data)
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> RawKmer for RuntimeSeq<MAX_N, WORDS, T> {
    fn raw_words(&self) -> &[T] {
        &self.data()[..self.data_size()]
    }

    fn from_raw(k: u32, data: &[T]) -> Self {
        Self::from_const_data(k as usize, data)
    }
}

/// Matches C++ kmer_index_traits::raw_equal_to.
pub struct RawEqualTo;

impl RawEqualTo {
    pub fn equal<K: RawKmer>(lhs: &K, rhs: &[K::Word]) -> bool {
        rhs.starts_with(lhs.raw_words())
    }
}

/// Matches C++ kmer_index_traits::raw_create.
pub struct RawCreate;

impl RawCreate {
    pub fn create<K: RawKmer>(k: u32, kmer: &mut [K::Word]) -> K {
        K::from_raw(k, kmer)
    }

    pub fn create_const<K: RawKmer>(k: u32, kmer: &[K::Word]) -> K {
        K::from_raw(k, kmer)
    }
}

/// Matches C++ kmer_index_traits::hash_function.
pub struct HashFunction;

impl HashFunction {
    pub fn hash<K: HashKmer>(k: &K, seed: u64) -> u64 {
        k.hash(u64::from(seed as u32)) as u64
    }

    pub fn hash_raw<K: HashKmer>(k: &[K::Word], seed: u64) -> u64 {
        K::hash_data(k, u64::from(seed as u32)) as u64
    }
}

pub struct KmerIndexTraits<K>(PhantomData<fn() -> K>);

impl<K: HashKmer> KmerIndexTraits<K> {
    /// Writes the native size, words per record, and offset before the
    /// page-aligned raw data. Owned file mappings can be borrowed directly.
    pub fn raw_serialize(
        writer: &mut (impl Write + Seek),
        data: &MmappedRecordArrayReader<K::Word>,
    ) -> io::Result<()> {
        Self::raw_serialize_words(writer, data.data(), data.elcnt())
    }

    pub fn raw_serialize_words(
        writer: &mut (impl Write + Seek),
        words: &[K::Word],
        elcnt: usize,
    ) -> io::Result<()> {
        if elcnt == 0 || !words.len().is_multiple_of(elcnt) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "incomplete packed k-mer records",
            ));
        }
        let sz = size_of_val(words);
        let page_size = get_page_size() as u64;
        sz.write_raw(writer)?;
        elcnt.write_raw(writer)?;

        let cpos = writer.stream_position()?;
        let offset_size = size_of::<usize>() as u64;
        let header_end = cpos.checked_add(offset_size).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "k-mer archive offset overflow")
        })?;
        let padding = (page_size - header_end % page_size) % page_size;
        let pos = header_end.checked_add(padding).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "k-mer archive offset overflow")
        })?;
        let off = (pos - cpos) as usize;
        off.write_raw(writer)?;
        writer.seek(SeekFrom::Start(pos))?;
        writer.write_all(cast_slice(words))
    }

    /// Reads an owned raw record array from a checkpoint file.
    pub fn raw_deserialize(
        reader: &mut (impl Read + Seek),
        file_name: &Path,
    ) -> io::Result<MmappedRecordArrayReader<K::Word>> {
        let (sz, elcnt, off) = Self::read_archive_location(reader)?;
        if sz == 0 {
            return MmappedRecordArrayReader::empty_archive(file_name, elcnt, off);
        }
        MmappedRecordArrayReader::read_owned(file_name, elcnt, false, off, sz)
    }

    /// Maps the raw record array in an immutable checkpoint file.
    ///
    /// # Safety
    ///
    /// The caller must ensure that the mapped file region cannot be modified
    /// or truncated while the returned storage or its borrowed records exist.
    pub unsafe fn raw_deserialize_mapped(
        reader: &mut (impl Read + Seek),
        file_name: &Path,
    ) -> io::Result<MmappedRecordArrayReader<K::Word>> {
        let (sz, elcnt, off) = Self::read_archive_location(reader)?;
        if sz == 0 {
            return MmappedRecordArrayReader::empty_archive(file_name, elcnt, off);
        }
        // SAFETY: The caller guarantees that the region remains immutable.
        unsafe { MmappedRecordArrayReader::new(file_name, elcnt, false, off, sz) }
    }

    fn read_archive_location(reader: &mut (impl Read + Seek)) -> io::Result<(usize, usize, u64)> {
        let sz = usize::read_raw(reader)?;
        let elcnt = usize::read_raw(reader)?;
        let off = usize::read_raw(reader)?;
        let padding = off.checked_sub(size_of::<usize>()).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "k-mer archive offset overlaps header",
            )
        })?;
        let pos = reader
            .stream_position()?
            .checked_add(padding as u64)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "k-mer archive offset overflow")
            })?;
        Ok((sz, elcnt, pos))
    }
}
