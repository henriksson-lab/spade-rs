// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use crate::common::sequence::nucl::{is_nucl, nucl};

use super::delegating_reader_wrapper::DelegatingWrapper;
use super::read_stream::{ReadStream, ReadStreamSource};
use super::single_read::SingleRead;

pub struct IdSettingReaderWrapper<'a> {
    base: DelegatingWrapper<'a, SingleRead>,
    next_id: usize,
}

impl<'a> IdSettingReaderWrapper<'a> {
    pub fn new(reader: ReadStream<'a, SingleRead>, start_id: usize) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
            next_id: start_id,
        }
    }
}

impl ReadStreamSource<SingleRead> for IdSettingReaderWrapper<'_> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        self.base.read(value)?;
        value.change_name(self.next_id.to_string().into_bytes());
        self.next_id = self.next_id.wrapping_add(1);
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}

pub struct PrefixAddingReaderWrapper<'a> {
    base: DelegatingWrapper<'a, SingleRead>,
    prefix: Vec<u8>,
}

impl<'a> PrefixAddingReaderWrapper<'a> {
    pub fn new(reader: ReadStream<'a, SingleRead>, prefix: &[u8]) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
            prefix: prefix.to_vec(),
        }
    }
}

impl ReadStreamSource<SingleRead> for PrefixAddingReaderWrapper<'_> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        self.base.read(value)?;
        let mut name = Vec::with_capacity(self.prefix.len() + value.name().len());
        name.extend_from_slice(&self.prefix);
        name.extend_from_slice(value.name());
        value.change_name(name);
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}

pub struct FixingWrapper<'a> {
    base: DelegatingWrapper<'a, SingleRead>,
}

impl<'a> FixingWrapper<'a> {
    fn make_valid(&self, read: &SingleRead) -> io::Result<SingleRead> {
        let mut sequence = read.get_sequence_string().to_vec();
        for (index, base) in sequence.iter_mut().enumerate() {
            if !is_nucl(*base) {
                *base = nucl((index % 4) as u8);
            }
        }
        SingleRead::with_comment(
            read.name().to_vec(),
            read.comment().to_vec(),
            sequence,
            (0, 0),
            true,
        )
    }

    pub fn new(reader: ReadStream<'a, SingleRead>) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
        }
    }
}

impl ReadStreamSource<SingleRead> for FixingWrapper<'_> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        self.base.read(value)?;
        if !value.is_valid() {
            *value = self.make_valid(value)?;
            debug_assert!(value.is_valid());
        }
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}

pub struct NonNuclCollapsingWrapper<'a> {
    base: DelegatingWrapper<'a, SingleRead>,
}

impl<'a> NonNuclCollapsingWrapper<'a> {
    fn make_valid(&self, read: &SingleRead) -> io::Result<SingleRead> {
        let sequence = read
            .get_sequence_string()
            .iter()
            .copied()
            .filter(|&base| is_nucl(base))
            .collect();
        SingleRead::with_comment(
            read.name().to_vec(),
            read.comment().to_vec(),
            sequence,
            (0, 0),
            true,
        )
    }

    pub fn new(reader: ReadStream<'a, SingleRead>) -> Self {
        Self {
            base: DelegatingWrapper::new(reader),
        }
    }
}

impl ReadStreamSource<SingleRead> for NonNuclCollapsingWrapper<'_> {
    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        self.base.read(value)?;
        if !value.is_valid() {
            *value = self.make_valid(value)?;
            debug_assert!(value.is_valid());
        }
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}
