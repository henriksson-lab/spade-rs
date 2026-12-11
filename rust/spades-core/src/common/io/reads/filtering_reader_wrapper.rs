// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use super::delegating_reader_wrapper::DelegatingWrapper;
use super::paired_read::{PairedRead, TellSeqRead};
use super::read_stream::{ReadStream, ReadStreamSource};
use super::read_stream_vector::ReadStreamList;
use super::single_read::SingleRead;

pub trait ReadValidity {
    fn is_valid(&self) -> bool;
}

impl ReadValidity for SingleRead {
    fn is_valid(&self) -> bool {
        SingleRead::is_valid(self)
    }
}

impl ReadValidity for PairedRead {
    fn is_valid(&self) -> bool {
        PairedRead::is_valid(self)
    }
}

impl ReadValidity for TellSeqRead {
    fn is_valid(&self) -> bool {
        PairedRead::is_valid(self)
    }
}

pub fn validity_filter<T: ReadValidity>(read: &mut T) -> bool {
    read.is_valid()
}

pub struct FilteringReaderWrapper<'a, T, F> {
    base: DelegatingWrapper<'a, T>,
    filter: F,
    eof: bool,
    next_read: T,
}

impl<'a, T, F: FnMut(&mut T) -> bool> FilteringReaderWrapper<'a, T, F> {
    pub fn new(reader: ReadStream<'a, T>, filter: F) -> io::Result<Self>
    where
        T: Default + Send,
    {
        let mut wrapper = Self {
            base: DelegatingWrapper::new(reader),
            filter,
            eof: false,
            next_read: T::default(),
        };
        wrapper.step_forward()?;
        Ok(wrapper)
    }

    fn step_forward(&mut self) -> io::Result<()> {
        self.eof = true;
        while !self.base.reader().eof() {
            self.base.reader().read(&mut self.next_read)?;
            if (self.filter)(&mut self.next_read) {
                self.eof = false;
                break;
            }
        }
        Ok(())
    }
}

impl<T, F> ReadStreamSource<T> for FilteringReaderWrapper<'_, T, F>
where
    T: Clone + Send,
    F: FnMut(&mut T) -> bool + Send,
{
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.eof
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        if self.eof {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "filtered read stream exhausted",
            ));
        }
        value.clone_from(&self.next_read);
        self.step_forward()
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()?;
        self.step_forward()
    }
}

pub fn filtering_wrap<'a, T, F>(
    reader: ReadStream<'a, T>,
    filter: F,
) -> io::Result<ReadStream<'a, T>>
where
    T: Clone + Default + Send + 'a,
    F: FnMut(&mut T) -> bool + Send + 'a,
{
    Ok(ReadStream::new_scoped(FilteringReaderWrapper::new(
        reader, filter,
    )?))
}

pub fn filtering_wrap_list<'a, T, F>(
    readers: ReadStreamList<'a, T>,
    filter: F,
) -> io::Result<ReadStreamList<'a, T>>
where
    T: Clone + Default + Send + 'a,
    F: FnMut(&mut T) -> bool + Clone + Send + 'a,
{
    let mut result = ReadStreamList::default();
    for reader in readers {
        result.push_back(filtering_wrap(reader, filter.clone())?);
    }
    Ok(result)
}
