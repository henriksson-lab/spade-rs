// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::any::Any;
use std::io::{self, Read, Write};

use crate::common::io::binary::NativeValue;

pub trait ReadSize {
    fn size(&self) -> usize;
    fn nucl_count(&self) -> u64;
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReadStreamStat {
    pub read_count: usize,
    pub max_len: usize,
    pub total_len: u64,
}

impl ReadStreamStat {
    pub fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.read_count.write_raw(stream)?;
        self.max_len.write_raw(stream)?;
        self.total_len.write_raw(stream)
    }

    pub fn read<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.read_count = usize::read_raw(stream)?;
        self.max_len = usize::read_raw(stream)?;
        self.total_len = u64::read_raw(stream)?;
        Ok(())
    }

    pub fn increase<T: ReadSize>(&mut self, read: &T) {
        self.read_count = self.read_count.wrapping_add(1);
        self.max_len = self.max_len.max(read.size());
        self.total_len = self.total_len.wrapping_add(read.nucl_count());
    }

    pub fn merge(&mut self, stat: &Self) {
        self.read_count = self.read_count.wrapping_add(stat.read_count);
        self.max_len = self.max_len.max(stat.max_len);
        self.total_len = self.total_len.wrapping_add(stat.total_len);
    }

    pub fn valid(&self) -> bool {
        self.read_count != 0
    }
}

/// A stream of owned read records. `eof` may advance past exhausted inputs.
pub trait ReadStreamSource<T>: Send {
    fn is_open(&self) -> bool;
    fn eof(&mut self) -> bool;
    fn read(&mut self, value: &mut T) -> io::Result<()>;
    fn close(&mut self) -> io::Result<()>;
    fn reset(&mut self) -> io::Result<()>;
}

trait ReadStreamConcept<T>: ReadStreamSource<T> {
    fn as_any_mut(&mut self) -> Option<&mut dyn Any>;
}

struct ReadStreamModel<S> {
    source: S,
    as_any_mut: fn(&mut S) -> Option<&mut dyn Any>,
}

impl<T, S: ReadStreamSource<T>> ReadStreamSource<T> for ReadStreamModel<S> {
    fn is_open(&self) -> bool {
        self.source.is_open()
    }

    fn eof(&mut self) -> bool {
        self.source.eof()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        self.source.read(value)
    }

    fn close(&mut self) -> io::Result<()> {
        self.source.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.source.reset()
    }
}

impl<T, S: ReadStreamSource<T>> ReadStreamConcept<T> for ReadStreamModel<S> {
    fn as_any_mut(&mut self) -> Option<&mut dyn Any> {
        (self.as_any_mut)(&mut self.source)
    }
}

pub struct ReadStream<'a, T> {
    source: Option<Box<dyn ReadStreamConcept<T> + 'a>>,
}

impl<T> Default for ReadStream<'_, T> {
    fn default() -> Self {
        Self { source: None }
    }
}

impl<'a, T> ReadStream<'a, T> {
    pub fn new<S: ReadStreamSource<T> + 'static>(source: S) -> Self {
        Self {
            source: Some(Box::new(ReadStreamModel {
                source,
                as_any_mut: |source| Some(source),
            })),
        }
    }

    /// Wraps a source that may borrow data for the lifetime of the stream.
    pub fn new_scoped<S: ReadStreamSource<T> + 'a>(source: S) -> Self {
        Self {
            source: Some(Box::new(ReadStreamModel {
                source,
                as_any_mut: |_| None,
            })),
        }
    }

    pub fn has_source(&self) -> bool {
        self.source.is_some()
    }

    pub fn is_open(&self) -> bool {
        self.source.as_ref().is_some_and(|source| source.is_open())
    }

    pub fn eof(&mut self) -> bool {
        self.source.as_mut().is_none_or(|source| source.eof())
    }

    pub fn read(&mut self, value: &mut T) -> io::Result<&mut Self> {
        self.source_mut()?.read(value)?;
        Ok(self)
    }

    pub fn close(&mut self) -> io::Result<()> {
        if let Some(source) = &mut self.source {
            source.close()?;
        }
        Ok(())
    }

    pub fn reset(&mut self) -> io::Result<()> {
        self.source_mut()?.reset()
    }

    pub fn recover<S: 'static>(&mut self) -> Option<&mut S> {
        self.source.as_mut()?.as_any_mut()?.downcast_mut()
    }

    fn source_mut(&mut self) -> io::Result<&mut (dyn ReadStreamConcept<T> + 'a)> {
        self.source
            .as_deref_mut()
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotConnected, "read stream has no source"))
    }
}
