// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::mem;

use super::read_stream::{ReadStream, ReadStreamSource};
use super::read_stream_vector::ReadStreamList;

pub struct MultifileStream<'a, T> {
    readers: ReadStreamList<'a, T>,
    current_reader_index: usize,
}

impl<'a, T> MultifileStream<'a, T> {
    pub fn new(readers: ReadStreamList<'a, T>) -> Self {
        Self {
            readers,
            current_reader_index: 0,
        }
    }

    pub fn from_reader(reader: ReadStream<'a, T>) -> Self {
        Self::new(ReadStreamList::from_reader(reader))
    }

    pub fn from_pair(first: ReadStream<'a, T>, second: ReadStream<'a, T>) -> Self {
        let mut readers = ReadStreamList::from_reader(first);
        readers.push_back(second);
        Self::new(readers)
    }

    pub fn size(&self) -> usize {
        self.readers.size()
    }
}

impl<T> ReadStreamSource<T> for MultifileStream<'_, T> {
    fn is_open(&self) -> bool {
        !self.readers.is_empty() && self.readers[0].is_open()
    }

    fn eof(&mut self) -> bool {
        while self.current_reader_index < self.readers.size()
            && self.readers[self.current_reader_index].eof()
        {
            self.current_reader_index += 1;
        }
        self.current_reader_index == self.readers.size()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        if !self.eof() {
            self.readers[self.current_reader_index].read(value)?;
        }
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.readers.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.readers.reset()?;
        self.current_reader_index = 0;
        Ok(())
    }
}

/// Temporarily joins streams and restores each source with its updated read state on drop.
pub struct ScopedMultifileStream<'scope, 'a, T> {
    stream: MultifileStream<'a, T>,
    originals: Vec<&'scope mut ReadStream<'a, T>>,
}

impl<'scope, 'a, T> ScopedMultifileStream<'scope, 'a, T> {
    pub fn new(reader: &'scope mut ReadStream<'a, T>) -> Self {
        Self::with_origins(vec![reader])
    }

    pub fn from_pair(
        first: &'scope mut ReadStream<'a, T>,
        second: &'scope mut ReadStream<'a, T>,
    ) -> Self {
        Self::with_origins(vec![first, second])
    }

    fn with_origins(mut originals: Vec<&'scope mut ReadStream<'a, T>>) -> Self {
        let mut readers = ReadStreamList::default();
        for original in &mut originals {
            readers.push_back(mem::take(*original));
        }
        Self {
            stream: MultifileStream::new(readers),
            originals,
        }
    }
}

impl<T> ReadStreamSource<T> for ScopedMultifileStream<'_, '_, T> {
    fn is_open(&self) -> bool {
        self.stream.is_open()
    }

    fn eof(&mut self) -> bool {
        self.stream.eof()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        self.stream.read(value)
    }

    fn close(&mut self) -> io::Result<()> {
        self.stream.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.stream.reset()
    }
}

impl<T> Drop for ScopedMultifileStream<'_, '_, T> {
    fn drop(&mut self) {
        for (original, reader) in self.originals.iter_mut().zip(&mut self.stream.readers) {
            **original = mem::take(reader);
        }
    }
}

pub fn scoped_multifile_wrap<'scope, 'a: 'scope, T: 'scope>(
    reader: &'scope mut ReadStream<'a, T>,
) -> ReadStream<'scope, T> {
    ReadStream::new_scoped(ScopedMultifileStream::new(reader))
}

pub fn scoped_multifile_wrap_pair<'scope, 'a: 'scope, T: 'scope>(
    first: &'scope mut ReadStream<'a, T>,
    second: &'scope mut ReadStream<'a, T>,
) -> ReadStream<'scope, T> {
    ReadStream::new_scoped(ScopedMultifileStream::from_pair(first, second))
}

pub fn multifile_wrap_pair<'a, T: 'a>(
    first: ReadStream<'a, T>,
    second: ReadStream<'a, T>,
) -> ReadStream<'a, T> {
    ReadStream::new_scoped(MultifileStream::from_pair(first, second))
}

pub fn multifile_wrap<'a, T: 'a>(readers: ReadStreamList<'a, T>) -> ReadStream<'a, T> {
    ReadStream::new_scoped(MultifileStream::new(readers))
}

pub fn wrap_pairs_in_multifiles<'a, T: 'a>(
    first: ReadStreamList<'a, T>,
    second: ReadStreamList<'a, T>,
) -> ReadStreamList<'a, T> {
    assert_eq!(first.size(), second.size());
    let mut result = ReadStreamList::default();
    for (first, second) in first.into_iter().zip(second) {
        result.push_back(multifile_wrap_pair(first, second));
    }
    result
}
