// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, sync::Arc};

use crate::common::sequence::sequence::Sequence;

use super::{
    delegating_reader_wrapper::DelegatingWrapper,
    paired_read::{PairedRead, PairedReadSeq},
    read_stream::{ReadStream, ReadStreamSource},
    single_read::{SingleRead, SingleReadSeq},
};

pub trait SequenceModifier: Send + Sync {
    fn modify(&self, sequence: &Sequence) -> Sequence;

    fn modify_read(&self, read: &SingleRead) -> io::Result<SingleRead> {
        let sequence = self.modify(&read.sequence(false));
        SingleRead::with_name(
            read.name().to_vec(),
            sequence.str().into_bytes(),
            (0, 0),
            true,
        )
    }

    fn modify_read_seq(&self, read: &SingleReadSeq) -> SingleReadSeq {
        SingleReadSeq::new(self.modify(&read.sequence()), (0, 0), u64::MAX)
    }
}

pub struct TrivialModifier;

impl SequenceModifier for TrivialModifier {
    fn modify(&self, sequence: &Sequence) -> Sequence {
        sequence.clone()
    }
}

pub trait ModifiableRead: Sized {
    fn modified(&self, modifier: &dyn SequenceModifier) -> io::Result<Self>;
}

impl ModifiableRead for SingleRead {
    fn modified(&self, modifier: &dyn SequenceModifier) -> io::Result<Self> {
        modifier.modify_read(self)
    }
}

impl ModifiableRead for PairedRead {
    fn modified(&self, modifier: &dyn SequenceModifier) -> io::Result<Self> {
        Ok(Self::new(
            modifier.modify_read(self.first())?,
            modifier.modify_read(self.second())?,
            self.orig_insert_size(),
        ))
    }
}

impl ModifiableRead for SingleReadSeq {
    fn modified(&self, modifier: &dyn SequenceModifier) -> io::Result<Self> {
        Ok(Self::new(
            modifier.modify(&self.sequence()),
            (self.get_left_offset(), self.get_right_offset()),
            u64::MAX,
        ))
    }
}

impl ModifiableRead for PairedReadSeq {
    fn modified(&self, modifier: &dyn SequenceModifier) -> io::Result<Self> {
        Ok(Self::new(
            modifier.modify_read_seq(self.first()),
            modifier.modify_read_seq(self.second()),
            self.orig_insert_size(),
        ))
    }
}

/// Applies sequence edits and clears the original quality scores.
pub struct ModifyingWrapper<'a, T> {
    reader: DelegatingWrapper<'a, T>,
    modifier: Arc<dyn SequenceModifier + 'a>,
}

impl<'a, T> ModifyingWrapper<'a, T> {
    pub fn new(reader: ReadStream<'a, T>, modifier: Arc<dyn SequenceModifier + 'a>) -> Self {
        Self {
            reader: DelegatingWrapper::new(reader),
            modifier,
        }
    }
}

impl<T: ModifiableRead> ReadStreamSource<T> for ModifyingWrapper<'_, T> {
    fn is_open(&self) -> bool {
        self.reader.is_open()
    }

    fn eof(&mut self) -> bool {
        self.reader.eof()
    }

    fn read(&mut self, read: &mut T) -> io::Result<()> {
        self.reader.read(read)?;
        *read = read.modified(self.modifier.as_ref())?;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.reader.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.reader.reset()
    }
}
