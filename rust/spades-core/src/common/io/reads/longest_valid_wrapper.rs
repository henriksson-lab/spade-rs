// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use crate::common::sequence::nucl::is_nucl;

use super::delegating_reader_wrapper::DelegatingWrapper;
use super::paired_read::{PairedRead, TellSeqRead};
use super::read_stream::{ReadStream, ReadStreamSource};
use super::read_stream_vector::ReadStreamList;
use super::single_read::SingleRead;

pub fn longest_valid_coords(read: &SingleRead) -> (usize, usize) {
    let mut best_len = 0;
    let mut best_pos = 0;
    let mut pos = None;
    let seq = read.get_sequence_string();
    for i in 0..=seq.len() {
        if seq.get(i).copied().is_some_and(is_nucl) {
            pos.get_or_insert(i);
        } else if let Some(start) = pos.take() {
            let len = i - start;
            if len > best_len {
                best_len = len;
                best_pos = start;
            }
        }
    }
    (best_pos, best_pos + best_len)
}

pub fn longest_valid(read: &mut SingleRead) -> io::Result<()> {
    let (from, to) = longest_valid_coords(read);
    let new_size = to - from;
    if new_size == 0 {
        *read = SingleRead::default();
    } else if new_size < read.size() {
        *read = read.substr(from, to, false)?;
    }
    Ok(())
}

pub fn longest_valid_pair(read: &mut PairedRead) -> io::Result<()> {
    longest_valid(read.first_mut())?;
    longest_valid(read.second_mut())
}

pub trait LongestValidRead {
    fn retain_longest_valid(&mut self) -> io::Result<()>;
}

impl LongestValidRead for SingleRead {
    fn retain_longest_valid(&mut self) -> io::Result<()> {
        longest_valid(self)
    }
}

impl LongestValidRead for PairedRead {
    fn retain_longest_valid(&mut self) -> io::Result<()> {
        longest_valid_pair(self)
    }
}

impl LongestValidRead for TellSeqRead {
    fn retain_longest_valid(&mut self) -> io::Result<()> {
        longest_valid_pair(self)
    }
}

pub struct LongestValidRetainingWrapper<'a, T> {
    base: DelegatingWrapper<'a, T>,
}

impl<'a, T> LongestValidRetainingWrapper<'a, T> {
    pub fn new(reader: ReadStream<'a, T>) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
        }
    }
}

impl<T: LongestValidRead> ReadStreamSource<T> for LongestValidRetainingWrapper<'_, T> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        self.base.read(value)?;
        value.retain_longest_valid()
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}

pub fn longest_valid_wrap<'a, T: LongestValidRead + 'a>(
    reader: ReadStream<'a, T>,
) -> ReadStream<'a, T> {
    ReadStream::new_scoped(LongestValidRetainingWrapper::new(reader))
}

pub fn longest_valid_wrap_list<'a, T: LongestValidRead + 'a>(
    readers: ReadStreamList<'a, T>,
) -> ReadStreamList<'a, T> {
    let mut result = ReadStreamList::default();
    for reader in readers {
        result.push_back(longest_valid_wrap(reader));
    }
    result
}
