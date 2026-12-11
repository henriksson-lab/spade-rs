// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use crate::common::sequence::nucl::is_nucl;

use super::delegating_reader_wrapper::DelegatingWrapper;
use super::read_stream::{ReadStream, ReadStreamSource};
use super::read_stream_vector::ReadStreamList;
use super::single_read::SingleRead;

pub struct SplittingWrapper<'a> {
    base: DelegatingWrapper<'a, SingleRead>,
    buffer: Vec<SingleRead>,
    buffer_position: usize,
    pending_error: Option<io::Error>,
}

impl<'a> SplittingWrapper<'a> {
    fn fill_buffer(&mut self, read: &SingleRead) -> io::Result<()> {
        self.buffer.clear();
        self.buffer_position = 0;
        let sequence = read.get_sequence_string();
        let mut start = 0;
        while start < sequence.len() {
            let mut end = start;
            while end < sequence.len() && is_nucl(sequence[end]) {
                end += 1;
            }
            if end > start {
                self.buffer.push(read.substr(start, end, true)?);
                start = end;
            } else {
                start += 1;
            }
        }
        Ok(())
    }

    fn skip(&mut self) -> io::Result<bool> {
        while !self.base.eof() && self.buffer_position == self.buffer.len() {
            let mut read = SingleRead::default();
            self.base.read(&mut read)?;
            self.fill_buffer(&read)?;
        }
        Ok(self.buffer_position != self.buffer.len())
    }

    pub fn new(reader: ReadStream<'a, SingleRead>) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
            buffer: Vec::new(),
            buffer_position: 0,
            pending_error: None,
        }
    }
}

impl ReadStreamSource<SingleRead> for SplittingWrapper<'_> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        if let Some(error) = self.pending_error.take() {
            return Err(error);
        }
        if !self.skip()? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "splitting read stream exhausted",
            ));
        }
        value.clone_from(&self.buffer[self.buffer_position]);
        self.buffer_position += 1;
        Ok(())
    }

    fn eof(&mut self) -> bool {
        if self.pending_error.is_some() {
            return false;
        }
        match self.skip() {
            Ok(has_read) => !has_read,
            Err(error) => {
                // eof() prefetches, so leave a failed prefetch for the next fallible read().
                self.pending_error = Some(error);
                false
            }
        }
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()?;
        self.pending_error = None;
        Ok(())
    }
}

pub fn splitting_wrap(reader: ReadStream<'_, SingleRead>) -> ReadStream<'_, SingleRead> {
    ReadStream::new_scoped(SplittingWrapper::new(reader))
}

pub fn splitting_wrap_list(
    readers: ReadStreamList<'_, SingleRead>,
) -> ReadStreamList<'_, SingleRead> {
    let mut result = ReadStreamList::default();
    for reader in readers {
        result.push_back(splitting_wrap(reader));
    }
    result
}
