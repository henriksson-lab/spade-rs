// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::fmt;
use std::io::{self, Read, Write};

use crate::common::io::binary::{NativeValue, Serializer};
use crate::common::sequence::nucl::{dignucl, is_nucl};
use crate::common::sequence::quality::Quality;
use crate::common::sequence::sequence::Sequence;
use crate::common::sequence::sequence_tools::{reverse, reverse_complement};

use super::file_read_flags::OffsetType;
use super::orientation::ReverseComplement;
use super::read_stream::ReadSize;

pub type SequenceOffset = u16;
const SINGLE_READ_OFFSET_MASK: SequenceOffset = 0x7fff;

#[derive(Clone, Default)]
pub struct SingleRead {
    name: Vec<u8>,
    comment: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    left_offset: SequenceOffset,
    right_offset: SequenceOffset,
    valid: bool,
}

impl SingleRead {
    pub fn with_quality_offset(
        name: Vec<u8>,
        comment: Vec<u8>,
        seq: Vec<u8>,
        qual: Vec<u8>,
        offset: OffsetType,
        offsets: (SequenceOffset, SequenceOffset),
        validate: bool,
    ) -> io::Result<Self> {
        let mut read = Self::with_quality(name, comment, seq, qual, offsets, validate)?;
        for value in &mut read.qual {
            *value = value.wrapping_sub(offset as u8);
        }
        Ok(read)
    }

    pub fn with_quality(
        name: Vec<u8>,
        comment: Vec<u8>,
        seq: Vec<u8>,
        qual: Vec<u8>,
        (left_offset, right_offset): (SequenceOffset, SequenceOffset),
        validate: bool,
    ) -> io::Result<Self> {
        let mut read = Self {
            name,
            comment,
            seq,
            qual,
            left_offset: left_offset & SINGLE_READ_OFFSET_MASK,
            right_offset: right_offset & SINGLE_READ_OFFSET_MASK,
            valid: false,
        };
        read.init(validate)?;
        Ok(read)
    }

    pub fn with_comment(
        name: Vec<u8>,
        comment: Vec<u8>,
        seq: Vec<u8>,
        offsets: (SequenceOffset, SequenceOffset),
        validate: bool,
    ) -> io::Result<Self> {
        Self::with_quality(name, comment, seq, Vec::new(), offsets, validate)
    }

    pub fn with_name(
        name: Vec<u8>,
        seq: Vec<u8>,
        offsets: (SequenceOffset, SequenceOffset),
        validate: bool,
    ) -> io::Result<Self> {
        Self::with_comment(name, Vec::new(), seq, offsets, validate)
    }

    pub fn new(
        seq: Vec<u8>,
        offsets: (SequenceOffset, SequenceOffset),
        validate: bool,
    ) -> io::Result<Self> {
        Self::with_name(Vec::new(), seq, offsets, validate)
    }

    pub fn is_valid(&self) -> bool {
        self.valid
    }

    pub fn validate(&mut self) -> io::Result<()> {
        if !self.qual.is_empty() && self.seq.len() != self.qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid read: length of sequence should equal to length of quality line",
            ));
        }
        self.valid = Self::is_valid_sequence(&self.seq);
        Ok(())
    }

    pub fn sequence(&self, rc: bool) -> Sequence {
        Sequence::from_sequence(self.seq.as_slice(), rc)
    }

    pub fn quality(&self) -> Quality {
        debug_assert!(self.valid);
        Quality::new(&self.qual)
    }

    pub fn name(&self) -> &[u8] {
        &self.name
    }

    pub fn comment(&self) -> &[u8] {
        &self.comment
    }

    pub fn size(&self) -> usize {
        self.seq.len()
    }

    pub fn qual_size(&self) -> usize {
        self.qual.len()
    }

    pub fn nucl_count(&self) -> usize {
        self.size()
    }

    pub fn get_sequence_string(&self) -> &[u8] {
        &self.seq
    }

    pub fn get_quality_string(&self) -> &[u8] {
        &self.qual
    }

    pub fn get_phred_quality_string(&self) -> Vec<u8> {
        self.qual
            .iter()
            .map(|value| value.wrapping_add(OffsetType::PhredOffset as u8))
            .collect()
    }

    pub fn get(&self, index: usize) -> u8 {
        let base = self.seq[index];
        debug_assert!(is_nucl(base));
        dignucl(base)
    }

    pub fn substr(&self, from: usize, to: usize, validate: bool) -> io::Result<Self> {
        assert!(from <= to && to <= self.size());
        let len = to - from;
        if len == self.size() {
            return Ok(self.clone());
        }
        if len == 0 {
            return Ok(Self::default());
        }
        self.substr_strict(from, to, validate)
    }

    pub fn change_name(&mut self, new_name: Vec<u8>) {
        self.name = new_name;
    }

    pub fn is_valid_sequence(seq: &[u8]) -> bool {
        seq.iter().copied().all(is_nucl)
    }

    pub fn get_left_offset(&self) -> SequenceOffset {
        self.left_offset
    }

    pub fn get_right_offset(&self) -> SequenceOffset {
        self.right_offset
    }

    pub fn bin_write<W: Write + ?Sized>(
        &self,
        stream: &mut W,
        rc: bool,
        tag: u64,
    ) -> io::Result<()> {
        write_sequence(&self.sequence(rc), stream)?;
        write_metadata(stream, self.left_offset, self.right_offset, rc, tag)
    }

    pub fn bin_read<R: Read + ?Sized>(&mut self, _stream: &mut R) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "packed reads omit names, comments, and qualities",
        ))
    }

    fn init(&mut self, validate: bool) -> io::Result<()> {
        if validate {
            self.validate()?;
        }
        Ok(())
    }

    fn substr_strict(&self, from: usize, to: usize, validate: bool) -> io::Result<Self> {
        let mut name = Vec::new();
        if let Some(prefix) = self.name.strip_suffix(b"_RC") {
            name.extend_from_slice(prefix);
            name.extend_from_slice(
                format!("_SUBSTR({},{})_RC", self.size() - to, self.size() - from).as_bytes(),
            );
        } else if !self.name.is_empty() {
            name.extend_from_slice(&self.name);
            name.extend_from_slice(format!("_SUBSTR({from},{to})").as_bytes());
        }

        let sequence = self.seq[from..to].to_vec();
        let offsets = (
            (from + usize::from(self.left_offset)) as SequenceOffset,
            (self.size() - to + usize::from(self.right_offset)) as SequenceOffset,
        );

        if !self.qual.is_empty() {
            let quality = self
                .qual
                .get(from..to.min(self.qual.len()))
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "quality is shorter than the requested substring",
                    )
                })?
                .to_vec();
            Self::with_quality(
                name,
                self.comment.clone(),
                sequence,
                quality,
                offsets,
                validate,
            )
        } else if !name.is_empty() || !self.comment.is_empty() {
            Self::with_comment(name, self.comment.clone(), sequence, offsets, validate)
        } else {
            Self::new(sequence, offsets, validate)
        }
    }
}

impl ReverseComplement for SingleRead {
    fn reverse_complement(&self) -> Self {
        let mut name = Vec::new();
        if let Some(prefix) = self.name.strip_suffix(b"_RC") {
            name.extend_from_slice(prefix);
        } else if !self.name.is_empty() {
            name.extend_from_slice(&self.name);
            name.extend_from_slice(b"_RC");
        }

        let sequence = reverse_complement(&self.seq);
        let offsets = (self.right_offset, self.left_offset);
        let read = if !self.qual.is_empty() {
            let quality = reverse(&self.qual);
            Self::with_quality(name, self.comment.clone(), sequence, quality, offsets, true)
        } else if !name.is_empty() {
            Self::with_comment(name, self.comment.clone(), sequence, offsets, true)
        } else {
            Self::new(sequence, offsets, true)
        };
        read.expect("reverse complement requires matching sequence and quality lengths")
    }
}

impl PartialEq for SingleRead {
    fn eq(&self, other: &Self) -> bool {
        self.seq == other.seq
    }
}

impl Eq for SingleRead {}

impl fmt::Display for SingleRead {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = if self.name.is_empty() {
            b"(empty)"
        } else {
            self.name.as_slice()
        };
        let comment = if self.comment.is_empty() {
            b"(empty)"
        } else {
            self.comment.as_slice()
        };
        writeln!(
            fmt,
            "Single read name={} comment= {} sequence={}",
            String::from_utf8_lossy(name),
            String::from_utf8_lossy(comment),
            String::from_utf8_lossy(&self.seq),
        )
    }
}

impl ReadSize for SingleRead {
    fn size(&self) -> usize {
        self.size()
    }

    fn nucl_count(&self) -> u64 {
        self.nucl_count() as u64
    }
}

#[derive(Clone)]
pub struct SingleReadSeq {
    seq: Sequence,
    left_offset: SequenceOffset,
    right_offset: SequenceOffset,
    tag: u64,
}

impl Default for SingleReadSeq {
    fn default() -> Self {
        Self::new(Sequence::default(), (0, 0), u64::MAX)
    }
}

impl SingleReadSeq {
    pub fn new(
        seq: Sequence,
        (left_offset, right_offset): (SequenceOffset, SequenceOffset),
        tag: u64,
    ) -> Self {
        Self {
            seq,
            left_offset,
            right_offset,
            tag,
        }
    }

    pub fn bin_read<R: Read + ?Sized>(&mut self, mut stream: &mut R) -> io::Result<()> {
        if !self.seq.bin_read(&mut stream) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "could not read packed sequence",
            ));
        }
        self.left_offset = SequenceOffset::read_raw(stream)?;
        self.right_offset = SequenceOffset::read_raw(stream)?;
        self.tag = u64::read_raw(stream)?;
        Ok(())
    }

    pub fn bin_write<W: Write + ?Sized>(&self, stream: &mut W, rc: bool) -> io::Result<()> {
        self.bin_write_with_tag(stream, rc, self.tag)
    }

    pub fn bin_write_with_tag<W: Write + ?Sized>(
        &self,
        stream: &mut W,
        rc: bool,
        tag: u64,
    ) -> io::Result<()> {
        if rc {
            write_sequence(&self.seq.reverse_complement(), stream)?;
        } else {
            write_sequence(&self.seq, stream)?;
        }
        write_metadata(stream, self.left_offset, self.right_offset, rc, tag)
    }

    pub fn sequence(&self) -> Sequence {
        self.seq.clone()
    }

    pub fn size(&self) -> usize {
        self.seq.size()
    }

    pub fn nucl_count(&self) -> usize {
        self.size()
    }

    pub fn tag(&self) -> u64 {
        self.tag
    }

    pub fn get_left_offset(&self) -> SequenceOffset {
        self.left_offset
    }

    pub fn get_right_offset(&self) -> SequenceOffset {
        self.right_offset
    }
}

impl ReverseComplement for SingleReadSeq {
    fn reverse_complement(&self) -> Self {
        Self::new(
            self.seq.reverse_complement(),
            (self.right_offset, self.left_offset),
            u64::MAX,
        )
    }
}

impl PartialEq for SingleReadSeq {
    fn eq(&self, other: &Self) -> bool {
        self.seq == other.seq
    }
}

impl Eq for SingleReadSeq {}

impl fmt::Display for SingleReadSeq {
    fn fmt(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(fmt, "Single read sequence={}", self.seq)
    }
}

impl ReadSize for SingleReadSeq {
    fn size(&self) -> usize {
        self.size()
    }

    fn nucl_count(&self) -> u64 {
        self.nucl_count() as u64
    }
}

impl Serializer for SingleReadSeq {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.bin_write(stream, false)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut value = Self::default();
        value.bin_read(stream)?;
        Ok(value)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_read(stream)
    }
}

fn write_sequence<W: Write + ?Sized>(seq: &Sequence, mut stream: &mut W) -> io::Result<()> {
    if seq.bin_write(&mut stream) {
        Ok(())
    } else {
        Err(io::Error::other("could not write packed sequence"))
    }
}

fn write_metadata<W: Write + ?Sized>(
    stream: &mut W,
    left: SequenceOffset,
    right: SequenceOffset,
    rc: bool,
    tag: u64,
) -> io::Result<()> {
    let (left, right) = if rc { (right, left) } else { (left, right) };
    left.write_raw(stream)?;
    right.write_raw(stream)?;
    tag.write_raw(stream)
}
