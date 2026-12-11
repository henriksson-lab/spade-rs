// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::fmt;
use std::io::{self, Read, Write};
use std::ops::{Deref, DerefMut, Index};

use super::orientation::{PairedReadParts, ReverseComplement};
use super::read_stream::ReadSize;
use super::single_read::{SequenceOffset, SingleRead, SingleReadSeq};

pub type InsertSize = i32;

pub trait PairedReadRecord: ReadSize {
    fn offsets(&self) -> (SequenceOffset, SequenceOffset);
    fn bin_read_record<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()>;
    fn bin_write_tagged<W: Write + ?Sized>(
        &self,
        stream: &mut W,
        rc: bool,
        tag: u64,
    ) -> io::Result<()>;
}

impl PairedReadRecord for SingleRead {
    fn offsets(&self) -> (SequenceOffset, SequenceOffset) {
        (self.get_left_offset(), self.get_right_offset())
    }

    fn bin_read_record<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_read(stream)
    }

    fn bin_write_tagged<W: Write + ?Sized>(
        &self,
        stream: &mut W,
        rc: bool,
        tag: u64,
    ) -> io::Result<()> {
        self.bin_write(stream, rc, tag)
    }
}

impl PairedReadRecord for SingleReadSeq {
    fn offsets(&self) -> (SequenceOffset, SequenceOffset) {
        (self.get_left_offset(), self.get_right_offset())
    }

    fn bin_read_record<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_read(stream)
    }

    fn bin_write_tagged<W: Write + ?Sized>(
        &self,
        stream: &mut W,
        rc: bool,
        tag: u64,
    ) -> io::Result<()> {
        self.bin_write_with_tag(stream, rc, tag)
    }
}

#[derive(Clone, Default, PartialEq, Eq)]
pub struct UniversalPairedRead<T> {
    first: T,
    second: T,
    insert_size: usize,
}

impl<T> UniversalPairedRead<T> {
    pub fn first_mut(&mut self) -> &mut T {
        &mut self.first
    }

    pub fn second_mut(&mut self) -> &mut T {
        &mut self.second
    }

    pub fn set_orig_insert_size(&mut self, insert_size: usize) {
        self.insert_size = insert_size;
    }

    pub fn first(&self) -> &T {
        &self.first
    }

    pub fn second(&self) -> &T {
        &self.second
    }

    pub fn orig_insert_size(&self) -> usize {
        self.insert_size
    }

    pub fn new(first: T, second: T, insert_size: usize) -> Self {
        Self {
            first,
            second,
            insert_size,
        }
    }
}

impl<T: ReadSize> UniversalPairedRead<T> {
    pub fn size(&self) -> usize {
        self.first.size().max(self.second.size())
    }

    pub fn nucl_count(&self) -> usize {
        self.first.size().wrapping_add(self.second.size())
    }
}

impl<T: PairedReadRecord> UniversalPairedRead<T> {
    pub fn corrected_insert_size(&self) -> InsertSize {
        self.insert_size
            .wrapping_sub(usize::from(self.first.offsets().0))
            .wrapping_sub(usize::from(self.second.offsets().1)) as InsertSize
    }

    pub fn distance(&self) -> InsertSize {
        self.corrected_insert_size()
            .wrapping_sub(self.second.size() as InsertSize)
    }

    pub fn gap(&self) -> InsertSize {
        self.corrected_insert_size()
            .wrapping_sub(self.nucl_count() as InsertSize)
    }

    pub fn bin_read<R: Read + ?Sized>(
        &mut self,
        stream: &mut R,
        estimated_insert_size: usize,
    ) -> io::Result<()> {
        self.first.bin_read_record(stream)?;
        self.second.bin_read_record(stream)?;
        self.insert_size = estimated_insert_size;
        Ok(())
    }

    pub fn bin_write<W: Write + ?Sized>(
        &self,
        stream: &mut W,
        rc1: bool,
        rc2: bool,
        tag1: u64,
        tag2: u64,
    ) -> io::Result<()> {
        self.first.bin_write_tagged(stream, rc1, tag1)?;
        self.second.bin_write_tagged(stream, rc2, tag2)
    }
}

impl UniversalPairedRead<SingleRead> {
    pub fn is_valid(&self) -> bool {
        self.first.is_valid() && self.second.is_valid()
    }
}

impl<T> Index<usize> for UniversalPairedRead<T> {
    type Output = T;

    fn index(&self, index: usize) -> &Self::Output {
        match index {
            0 => &self.first,
            1 => &self.second,
            _ => panic!("paired read index out of bounds: {index}"),
        }
    }
}

impl<T: ReverseComplement> ReverseComplement for UniversalPairedRead<T> {
    fn reverse_complement(&self) -> Self {
        Self::new(
            self.second.reverse_complement(),
            self.first.reverse_complement(),
            self.insert_size,
        )
    }
}

impl<T: ReverseComplement> PairedReadParts for UniversalPairedRead<T> {
    type Read = T;

    fn first_mut(&mut self) -> &mut T {
        self.first_mut()
    }

    fn second_mut(&mut self) -> &mut T {
        self.second_mut()
    }
}

impl<T: ReadSize> ReadSize for UniversalPairedRead<T> {
    fn size(&self) -> usize {
        self.size()
    }

    fn nucl_count(&self) -> u64 {
        self.nucl_count() as u64
    }
}

pub type PairedRead = UniversalPairedRead<SingleRead>;
pub type PairedReadSeq = UniversalPairedRead<SingleReadSeq>;

#[derive(Clone, Default)]
pub struct TellSeqRead {
    pair: PairedRead,
    aux: SingleRead,
}

impl TellSeqRead {
    pub fn aux(&self) -> &SingleRead {
        &self.aux
    }

    pub fn aux_mut(&mut self) -> &mut SingleRead {
        &mut self.aux
    }

    pub fn new(first: SingleRead, second: SingleRead, insert_size: usize, aux: SingleRead) -> Self {
        Self {
            pair: PairedRead::new(first, second, insert_size),
            aux,
        }
    }
}

impl Deref for TellSeqRead {
    type Target = PairedRead;

    fn deref(&self) -> &Self::Target {
        &self.pair
    }
}

impl DerefMut for TellSeqRead {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.pair
    }
}

impl Index<usize> for TellSeqRead {
    type Output = SingleRead;

    fn index(&self, index: usize) -> &Self::Output {
        &self.pair[index]
    }
}

impl ReverseComplement for TellSeqRead {
    fn reverse_complement(&self) -> Self {
        Self {
            pair: self.pair.reverse_complement(),
            aux: self.aux.clone(),
        }
    }
}

impl PairedReadParts for TellSeqRead {
    type Read = SingleRead;

    fn first_mut(&mut self) -> &mut SingleRead {
        self.pair.first_mut()
    }

    fn second_mut(&mut self) -> &mut SingleRead {
        self.pair.second_mut()
    }
}

impl ReadSize for TellSeqRead {
    fn size(&self) -> usize {
        self.pair.size()
    }

    fn nucl_count(&self) -> u64 {
        self.pair.nucl_count() as u64
    }
}

impl PartialEq for TellSeqRead {
    fn eq(&self, other: &Self) -> bool {
        self.pair == other.pair
    }
}

impl Eq for TellSeqRead {}

impl fmt::Display for PairedRead {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            fmt,
            "Single read first={} second={}",
            self.first(),
            self.second()
        )
    }
}

impl fmt::Display for TellSeqRead {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            fmt,
            "Single read first={} second={} aux={}",
            self.first(),
            self.second(),
            self.aux()
        )
    }
}

impl fmt::Display for PairedReadSeq {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            fmt,
            "Paired read first={} second={}",
            self.first(),
            self.second()
        )
    }
}
