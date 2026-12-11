// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::ops::Index;

use super::read_stream::{ReadStream, ReadStreamSource};
use super::read_stream_vector::ReadStreamList;

/// Reads the first and second records of each pair consecutively.
pub struct SquashingWrapper<'a, P> {
    reader: ReadStream<'a, P>,
    paired_read: P,
    index: usize,
}

impl<'a, P> SquashingWrapper<'a, P> {
    pub fn new(reader: ReadStream<'a, P>) -> Self
    where
        P: Default,
    {
        Self {
            reader,
            paired_read: P::default(),
            index: 0,
        }
    }

    pub fn unwrap(&mut self) -> &mut ReadStream<'a, P> {
        &mut self.reader
    }

    pub fn recover<S: 'static>(&mut self) -> Option<&mut S> {
        self.reader.recover()
    }
}

impl<P> ReadStreamSource<P::Output> for SquashingWrapper<'_, P>
where
    P: Index<usize> + Send,
    P::Output: Clone,
{
    fn is_open(&self) -> bool {
        self.reader.is_open()
    }

    fn eof(&mut self) -> bool {
        self.index == 0 && self.reader.eof()
    }

    fn read(&mut self, value: &mut P::Output) -> io::Result<()> {
        if self.index == 0 {
            self.reader.read(&mut self.paired_read)?;
        }
        value.clone_from(&self.paired_read[self.index]);
        self.index = 1 - self.index;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.reader.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.index = 0;
        self.reader.reset()
    }
}

pub fn squashing_wrap<'a, P>(reader: ReadStream<'a, P>) -> ReadStream<'a, P::Output>
where
    P: Index<usize> + Default + Send + 'a,
    P::Output: Clone,
{
    ReadStream::new_scoped(SquashingWrapper::new(reader))
}

pub fn squashing_wrap_list<'a, P>(readers: ReadStreamList<'a, P>) -> ReadStreamList<'a, P::Output>
where
    P: Index<usize> + Default + Send + 'a,
    P::Output: Clone,
{
    let mut result = ReadStreamList::default();
    for reader in readers {
        result.push_back(squashing_wrap(reader));
    }
    result
}
