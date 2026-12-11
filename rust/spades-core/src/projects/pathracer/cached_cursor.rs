// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::HashMap,
    fmt,
    io::{self, Read, Write},
};

use crate::common::io::binary::{Serializer, bin_read, bin_write};

use super::cursor::Cursor;

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct CachedCursor(u32);

impl CachedCursor {
    pub fn new(index: u32) -> Self {
        Self(index)
    }

    pub fn index(self) -> u32 {
        self.0
    }

    pub fn next_slice(self, context: &CachedCursorContext) -> &[Self] {
        &context.nexts[self.index() as usize]
    }

    pub fn prev_slice(self, context: &CachedCursorContext) -> &[Self] {
        &context.prevs[self.index() as usize]
    }
}

impl Default for CachedCursor {
    fn default() -> Self {
        Self(u32::MAX)
    }
}

impl Cursor for CachedCursor {
    type Context = CachedCursorContext;

    fn letter(self, context: &Self::Context) -> u8 {
        context.letters[self.index() as usize]
    }

    fn is_empty(self) -> bool {
        self.index() == u32::MAX
    }

    fn next(self, context: &Self::Context) -> Vec<Self> {
        self.next_slice(context).to_vec()
    }

    fn prev(self, context: &Self::Context) -> Vec<Self> {
        self.prev_slice(context).to_vec()
    }
}

impl fmt::Display for CachedCursor {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_empty() {
            out.write_str("(@)")
        } else {
            write!(out, "({})", self.index())
        }
    }
}

impl Serializer for CachedCursor {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.0)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let index: u64 = bin_read(stream)?;
        u32::try_from(index).map(Self).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "cached cursor index exceeds u32",
            )
        })
    }
}

#[derive(Default)]
pub struct CachedCursorContext {
    letters: Vec<u8>,
    nexts: Vec<Vec<CachedCursor>>,
    prevs: Vec<Vec<CachedCursor>>,
}

impl CachedCursorContext {
    pub fn new<C: Cursor>(cursors: &[C], context: &C::Context) -> Self {
        assert!(cursors.len() < u32::MAX as usize);
        let cursor_to_index: HashMap<_, _> = cursors
            .iter()
            .copied()
            .enumerate()
            .map(|(i, cursor)| (cursor, i as u32))
            .collect();
        let indices = |entries: Vec<C>| {
            entries
                .into_iter()
                .map(|cursor| {
                    CachedCursor::new(cursor_to_index.get(&cursor).copied().unwrap_or_default())
                })
                .collect()
        };
        let mut result = Self::default();
        for &cursor in cursors {
            result.letters.push(cursor.letter(context));
            result.nexts.push(indices(cursor.next(context)));
            result.prevs.push(indices(cursor.prev(context)));
        }
        result
    }

    pub fn unpack_path<C: Copy>(path: &[CachedCursor], cursors: &[C]) -> Vec<C> {
        path.iter()
            .map(|cursor| cursors[cursor.index() as usize])
            .collect()
    }

    pub(super) fn letters(&self) -> &[u8] {
        &self.letters
    }

    pub fn cursors(&self) -> Vec<CachedCursor> {
        assert!(self.letters.len() < u32::MAX as usize);
        (0..self.letters.len() as u32)
            .map(CachedCursor::new)
            .collect()
    }
}

impl Serializer for CachedCursorContext {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.letters)?;
        bin_write(stream, &self.nexts)?;
        bin_write(stream, &self.prevs)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let context = Self {
            letters: bin_read(stream)?,
            nexts: bin_read(stream)?,
            prevs: bin_read(stream)?,
        };
        let len = context.letters.len();
        if len >= u32::MAX as usize
            || context.nexts.len() != len
            || context.prevs.len() != len
            || context
                .nexts
                .iter()
                .chain(&context.prevs)
                .flatten()
                .any(|cursor| cursor.index() as usize >= len)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid cached cursor archive",
            ));
        }
        Ok(context)
    }
}
