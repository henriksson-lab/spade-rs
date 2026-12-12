// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs;
use std::io;
use std::mem::size_of;
use std::path::Path;

use super::mmapped_reader::{
    DEFAULT_BLOCK_SIZE, MmappedFileRecordArrayIterator, MmappedReader, get_page_size, round_up,
};
use crate::common::kmer_index::kmer_mph::kmer_buckets::HashKmer;
use crate::common::kmer_index::kmer_mph::kmer_index_traits::RawKmer;
use crate::common::sequence::{
    rtseq::RuntimeSeq,
    seq::{Seq, SeqWord},
};

pub type RawKmerIterator<K> = MmappedFileRecordArrayIterator<<K as HashKmer>::Word>;

// These windows are eagerly copied, so keep each stream's resident buffer
// small when a splitter opens every bucket before consuming any of them.
const OWNED_KMER_BLOCK_SIZE: usize = 1024 * 1024;

pub trait RawKmerWord: RawKmer {
    fn word_count(k: usize) -> usize;
}

impl<const N: usize, const WORDS: usize, T: SeqWord> RawKmerWord for RuntimeSeq<N, WORDS, T> {
    fn word_count(k: usize) -> usize {
        Self::get_data_size(k)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> RawKmerWord for Seq<N, WORDS, T> {
    fn word_count(k: usize) -> usize {
        Self::get_data_size(k)
    }
}

fn bounds<K: RawKmerWord>(
    path: &Path,
    k: usize,
    amount: usize,
    block_size: usize,
) -> io::Result<(usize, usize, Vec<(u64, usize)>)> {
    if amount == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected at least one k-mer stream",
        ));
    }
    let words = K::word_count(k);
    let alignment = get_page_size()
        .checked_mul(words)
        .and_then(|bytes| bytes.checked_mul(size_of::<K::Word>()))
        .filter(|&value| value != 0)
        .ok_or_else(|| io::Error::other("invalid k-mer stream alignment"))?;
    let length = usize::try_from(fs::metadata(path)?.len()).map_err(io::Error::other)?;
    let block = round_up(length.min(block_size), alignment);
    if amount == 1 {
        return Ok((words, block, vec![(0, length)]));
    }
    let chunk = round_up(length / amount, alignment);
    let chunk = if chunk == 0 || chunk > length {
        length
    } else {
        chunk
    };
    let mut ranges = Vec::new();
    let mut offset = 0;
    while offset < length {
        let count = (length - offset).min(chunk);
        ranges.push((offset as u64, count));
        offset += count;
    }
    Ok((words, block, ranges))
}

/// # Safety
/// The caller must keep the file immutable for the lifetime of the returned reader.
pub unsafe fn make_raw_kmer_iterator<K: RawKmerWord>(
    path: &Path,
    k: usize,
) -> io::Result<RawKmerIterator<K>> {
    // SAFETY: Delegated to this wrapper's caller, including every chunk.
    let mut readers = unsafe { make_raw_kmer_iterators::<K>(path, k, 1) }?;
    Ok(readers.pop().expect("one k-mer stream"))
}

/// # Safety
/// The caller must keep the whole file immutable until all readers are dropped.
pub unsafe fn make_raw_kmer_iterators<K: RawKmerWord>(
    path: &Path,
    k: usize,
    amount: usize,
) -> io::Result<Vec<RawKmerIterator<K>>> {
    let (words, block, ranges) = bounds::<K>(path, k, amount, DEFAULT_BLOCK_SIZE)?;
    ranges
        .into_iter()
        .map(|(offset, length)| {
            // SAFETY: Delegated to the caller of this function.
            let reader = unsafe { MmappedReader::new(path, false, block, offset, length) }?;
            RawKmerIterator::<K>::new(reader, words)
        })
        .collect()
}

pub fn read_owned_kmer_iterators<K: RawKmerWord>(
    path: &Path,
    k: usize,
    amount: usize,
) -> io::Result<Vec<RawKmerIterator<K>>> {
    read_owned_kmer_iterators_partition::<K>(path, k, amount, 0, 1)
}

pub fn read_owned_kmer_iterators_partition<K: RawKmerWord>(
    path: &Path,
    k: usize,
    amount: usize,
    partition: usize,
    partitions: usize,
) -> io::Result<Vec<RawKmerIterator<K>>> {
    if partition >= partitions {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid k-mer reader partition",
        ));
    }
    let (words, block, ranges) = bounds::<K>(path, k, amount, OWNED_KMER_BLOCK_SIZE)?;
    ranges
        .into_iter()
        .skip(partition)
        .step_by(partitions)
        .map(|(offset, length)| {
            let reader = MmappedReader::read_owned(path, false, block, offset, length)?;
            RawKmerIterator::<K>::new(reader, words)
        })
        .collect()
}
