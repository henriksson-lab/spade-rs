// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use super::read_stream::{ReadStream, ReadStreamSource};

pub struct DelegatingWrapper<'a, T> {
    reader: ReadStream<'a, T>,
}

impl<'a, T> DelegatingWrapper<'a, T> {
    pub fn new(reader: ReadStream<'a, T>) -> Self {
        Self { reader }
    }

    pub fn unwrap(&mut self) -> &mut ReadStream<'a, T> {
        self.reader()
    }

    pub fn recover<S: 'static>(&mut self) -> Option<&mut S> {
        self.reader().recover()
    }

    pub(super) fn reader(&mut self) -> &mut ReadStream<'a, T> {
        &mut self.reader
    }
}

impl<T> ReadStreamSource<T> for DelegatingWrapper<'_, T> {
    fn is_open(&self) -> bool {
        self.reader.is_open()
    }

    fn eof(&mut self) -> bool {
        self.reader.eof()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        self.reader.read(value)?;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.reader.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.reader.reset()
    }
}
