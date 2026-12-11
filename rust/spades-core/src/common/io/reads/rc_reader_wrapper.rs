// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use crate::common::library::library_fwd::LibraryOrientation;

use super::delegating_reader_wrapper::DelegatingWrapper;
use super::orientation::{OrientationChanger, PairedReadParts, ReverseComplement};
use super::read_stream::{ReadStream, ReadStreamSource};
use super::read_stream_vector::ReadStreamList;

pub struct RcWrapper<'a, T> {
    base: DelegatingWrapper<'a, T>,
    rc_read: T,
    was_rc: bool,
}

impl<'a, T: Default> RcWrapper<'a, T> {
    pub fn new(reader: ReadStream<'a, T>) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
            rc_read: T::default(),
            was_rc: true,
        }
    }
}

impl<T: Clone + ReverseComplement + Send> ReadStreamSource<T> for RcWrapper<'_, T> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.was_rc && self.base.eof()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        if self.was_rc {
            self.base.read(value)?;
            self.rc_read.clone_from(value);
        } else {
            *value = self.rc_read.reverse_complement();
        }
        self.was_rc = !self.was_rc;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.was_rc = true;
        self.base.reset()
    }
}

pub fn rc_wrap<'a, T>(reader: ReadStream<'a, T>) -> ReadStream<'a, T>
where
    T: Default + Clone + ReverseComplement + Send + 'a,
{
    ReadStream::new_scoped(RcWrapper::new(reader))
}

pub fn rc_wrap_list<'a, T>(readers: ReadStreamList<'a, T>) -> ReadStreamList<'a, T>
where
    T: Default + Clone + ReverseComplement + Send + 'a,
{
    let mut result = ReadStreamList::default();
    for reader in readers {
        result.push_back(rc_wrap(reader));
    }
    result
}

pub struct OrientationChangingWrapper<'a, T> {
    base: DelegatingWrapper<'a, T>,
    changer: OrientationChanger,
}

impl<'a, T> OrientationChangingWrapper<'a, T> {
    pub fn new(reader: ReadStream<'a, T>, orientation: LibraryOrientation) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
            changer: OrientationChanger::new(orientation),
        }
    }
}

impl<T: PairedReadParts> ReadStreamSource<T> for OrientationChangingWrapper<'_, T> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        self.base.read(value)?;
        self.changer.apply(value);
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}
