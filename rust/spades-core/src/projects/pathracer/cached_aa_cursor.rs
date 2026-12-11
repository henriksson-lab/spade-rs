// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{HashMap, hash_map::Entry},
    fmt,
    io::{self, Read, Write},
};

use crate::common::io::binary::{Serializer, bin_read, bin_write};

use super::aa_cursor::{AAGraphCursor, make_aa_cursors};
use super::cursor::Cursor;

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct CachedAACursor(u64);

impl CachedAACursor {
    pub fn new(index: usize, mask: u8) -> Self {
        Self(((index as u64) << 3) | u64::from(mask & 7))
    }

    pub fn index(self) -> usize {
        (self.0 >> 3) as usize
    }

    pub fn mask(self) -> u8 {
        self.0 as u8 & 7
    }

    pub fn to_size_t(self) -> u64 {
        self.0
    }

    pub fn triplet_form(self) -> Self {
        Self(self.0 | 7)
    }

    pub fn nucl_cursor_indices(self, context: &CachedAACursorContext) -> Vec<usize> {
        if self.is_empty() {
            return Vec::new();
        }
        context.triplets[self.index()]
            .iter()
            .enumerate()
            .filter_map(|(i, &id)| (self.mask() & (1 << i) != 0).then_some(id as usize))
            .collect()
    }

    pub fn next_slice(self, context: &CachedAACursorContext) -> &[Self] {
        assert!(!self.is_empty());
        &context.nexts[self.index()]
    }

    pub fn prev_slice(self, context: &CachedAACursorContext) -> &[Self] {
        assert!(!self.is_empty());
        &context.prevs[self.index()]
    }

    pub fn next_frame_shift_slice(self, context: &CachedAACursorContext) -> &[Self] {
        assert!(!self.is_empty());
        &context.nexts_frame_shift[self.index()]
    }
}

impl Default for CachedAACursor {
    fn default() -> Self {
        Self(u64::MAX & !7)
    }
}

impl Cursor for CachedAACursor {
    type Context = CachedAACursorContext;

    fn letter(self, context: &Self::Context) -> u8 {
        match self.mask() {
            0b111 => context.letters[self.index()],
            0b110 => b'=',
            0b100 => b'-',
            _ => b'*',
        }
    }

    fn is_empty(self) -> bool {
        self.mask() == 0
    }

    fn next(self, context: &Self::Context) -> Vec<Self> {
        self.next_slice(context).to_vec()
    }

    fn prev(self, context: &Self::Context) -> Vec<Self> {
        self.prev_slice(context).to_vec()
    }

    fn next_frame_shift(self, context: &Self::Context) -> Vec<Self> {
        self.next_frame_shift_slice(context).to_vec()
    }

    fn triplet_form(self) -> Self {
        CachedAACursor::triplet_form(self)
    }
}

impl fmt::Display for CachedAACursor {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_empty() {
            out.write_str("(@)")
        } else {
            write!(out, "({}:{:03b})", self.index(), self.mask())
        }
    }
}

impl Serializer for CachedAACursor {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.index())?;
        bin_write(stream, &self.mask())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let index = bin_read(stream)?;
        let mask = bin_read(stream)?;
        if !matches!(mask, 4 | 6 | 7) || index as u64 > u64::MAX >> 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid cached amino-acid cursor",
            ));
        }
        Ok(Self::new(index, mask))
    }
}

#[derive(Default)]
pub struct CachedAACursorContext {
    triplets: Vec<[u32; 3]>,
    letters: Vec<u8>,
    nexts: Vec<Vec<CachedAACursor>>,
    prevs: Vec<Vec<CachedAACursor>>,
    nexts_frame_shift: Vec<Vec<CachedAACursor>>,
}

impl CachedAACursorContext {
    pub fn new<C: Cursor>(cursors: &[C], context: &C::Context) -> Self {
        assert!(cursors.len() < u32::MAX as usize);
        let cursor_to_index: HashMap<_, _> = cursors
            .iter()
            .copied()
            .enumerate()
            .map(|(i, cursor)| (cursor, i as u32))
            .collect();
        let mut aa_cursor_to_index = HashMap::new();
        let mut result = Self::default();
        let mut get_or_create = |cursor: AAGraphCursor<C>| {
            assert!(!cursor.is_empty());
            let full = cursor.triplet_form();
            if let Entry::Vacant(entry) = aa_cursor_to_index.entry(full) {
                entry.insert(result.triplets.len());
                result.triplets.push(
                    full.triplet_cursors()
                        .map(|base| cursor_to_index.get(&base).copied().unwrap_or_default()),
                );
                result.letters.push(full.letter(context));
            }
        };

        for cursor in make_aa_cursors(cursors, context) {
            for cursor in std::iter::once(cursor)
                .chain(cursor.next(context))
                .chain(cursor.prev(context))
                .chain(cursor.next_frame_shift(context))
            {
                get_or_create(cursor);
            }
        }
        let cached = |cursor: AAGraphCursor<C>| {
            CachedAACursor::new(aa_cursor_to_index[&cursor.triplet_form()], cursor.mask())
        };
        for i in 0..result.triplets.len() {
            let cursor = result.unpack_cursor(CachedAACursor::new(i, 7), cursors);
            result
                .nexts
                .push(cursor.next(context).into_iter().map(cached).collect());
            result
                .prevs
                .push(cursor.prev(context).into_iter().map(cached).collect());
            result.nexts_frame_shift.push(
                cursor
                    .next_frame_shift(context)
                    .into_iter()
                    .map(cached)
                    .collect(),
            );
        }
        result
    }

    pub fn unpack_cursor<C: Cursor>(
        &self,
        cursor: CachedAACursor,
        cursors: &[C],
    ) -> AAGraphCursor<C> {
        let [c0, c1, c2] = self.triplets[cursor.index()].map(|index| cursors[index as usize]);
        AAGraphCursor::new(c0, c1, c2, cursor.mask())
    }

    pub fn unpack_path<C: Cursor>(
        &self,
        path: &[CachedAACursor],
        cursors: &[C],
    ) -> Vec<AAGraphCursor<C>> {
        path.iter()
            .map(|&cursor| self.unpack_cursor(cursor, cursors))
            .collect()
    }

    pub(super) fn triplets(&self) -> &[[u32; 3]] {
        &self.triplets
    }

    pub(super) fn letters(&self) -> &[u8] {
        &self.letters
    }

    pub fn cursors(&self) -> Vec<CachedAACursor> {
        (0..self.letters.len())
            .map(|i| CachedAACursor::new(i, 7))
            .collect()
    }
}

impl Serializer for CachedAACursorContext {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.triplets)?;
        bin_write(stream, &self.letters)?;
        bin_write(stream, &self.nexts)?;
        bin_write(stream, &self.prevs)?;
        bin_write(stream, &self.nexts_frame_shift)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let context = Self {
            triplets: bin_read(stream)?,
            letters: bin_read(stream)?,
            nexts: bin_read(stream)?,
            prevs: bin_read(stream)?,
            nexts_frame_shift: bin_read(stream)?,
        };
        let len = context.letters.len();
        if context.triplets.len() != len
            || context.nexts.len() != len
            || context.prevs.len() != len
            || context.nexts_frame_shift.len() != len
            || context
                .nexts
                .iter()
                .chain(&context.prevs)
                .chain(&context.nexts_frame_shift)
                .flatten()
                .any(|cursor| cursor.index() >= len)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid cached amino-acid cursor archive",
            ));
        }
        Ok(context)
    }
}
