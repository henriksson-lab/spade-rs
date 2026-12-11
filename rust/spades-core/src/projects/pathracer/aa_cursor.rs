// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::io::binary::Serializer;
use std::fmt;
use std::io::{self, Read, Write};

use crate::common::sequence::aa::{to_aa, to_one_letter};

use super::cursor::Cursor;
use super::utils::{NativeCursorHash, hash_size_t_pair};

#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct AAGraphCursor<C> {
    c0: C,
    c1: C,
    c2: C,
    mask: u8,
}

impl<C: Cursor> AAGraphCursor<C> {
    pub fn new(c0: C, c1: C, c2: C, mask: u8) -> Self {
        Self { c0, c1, c2, mask }
    }

    pub fn mask(self) -> u8 {
        self.mask
    }

    pub fn next_frame_shift(self, context: &C::Context) -> Vec<Self> {
        let mut result = Vec::with_capacity(20);
        for cursor in self.c2.next(context) {
            result.push(Self::new(self.c1, self.c2, cursor, 0b100));
            for next in cursor.next(context) {
                result.push(Self::new(self.c2, cursor, next, 0b110));
            }
        }
        result
    }

    pub fn triplet_cursors(self) -> [C; 3] {
        [self.c0, self.c1, self.c2]
    }

    pub fn nucl_cursors(self) -> Vec<C> {
        self.triplet_cursors()
            .into_iter()
            .enumerate()
            .filter_map(|(i, cursor)| (self.mask & (1 << i) != 0).then_some(cursor))
            .collect()
    }

    pub fn triplet_form(mut self) -> Self {
        self.mask = 0b111;
        self
    }

    fn from_bases_next(cursors: &[C], context: &C::Context) -> Vec<Self> {
        let mut result = Vec::with_capacity(64);
        for &cursor in cursors {
            for next in cursor.next(context) {
                for next2 in next.next(context) {
                    result.push(Self::new(cursor, next, next2, 0b111));
                }
            }
        }
        result
    }

    fn from_bases_prev(cursors: &[C], context: &C::Context) -> Vec<Self> {
        let mut result = Vec::with_capacity(64);
        for &cursor in cursors {
            for previous in cursor.prev(context) {
                for previous2 in previous.prev(context) {
                    result.push(Self::new(previous2, previous, cursor, 0b111));
                }
            }
        }
        result
    }
}

impl<C: Cursor> Cursor for AAGraphCursor<C> {
    type Context = C::Context;

    fn letter(self, context: &Self::Context) -> u8 {
        match self.mask {
            0b111 => to_one_letter(to_aa(
                self.c0.letter(context),
                self.c1.letter(context),
                self.c2.letter(context),
            )),
            0b110 => b'=',
            0b100 => b'-',
            _ => b'*',
        }
    }

    fn is_empty(self) -> bool {
        self.c0.is_empty() && self.c1.is_empty() && self.c2.is_empty()
    }

    fn prev(self, context: &Self::Context) -> Vec<Self> {
        Self::from_bases_prev(&self.c0.prev(context), context)
    }

    fn next(self, context: &Self::Context) -> Vec<Self> {
        Self::from_bases_next(&self.c2.next(context), context)
    }

    fn next_frame_shift(self, context: &Self::Context) -> Vec<Self> {
        AAGraphCursor::next_frame_shift(self, context)
    }

    fn triplet_form(self) -> Self {
        AAGraphCursor::triplet_form(self)
    }
}

impl<C: Cursor + fmt::Display> fmt::Display for AAGraphCursor<C> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_empty() {
            out.write_str("(@)")
        } else {
            write!(out, "({}, {}, {})", self.c0, self.c1, self.c2)
        }
    }
}

pub fn make_aa_cursors<C: Cursor>(cursors: &[C], context: &C::Context) -> Vec<AAGraphCursor<C>> {
    AAGraphCursor::from_bases_next(cursors, context)
}

impl<C: NativeCursorHash> NativeCursorHash for AAGraphCursor<C> {
    fn native_hash(&self) -> usize {
        let hash = hash_size_t_pair(0xDEADBEEF, self.c0.native_hash());
        let hash = hash_size_t_pair(hash, self.c1.native_hash());
        let hash = hash_size_t_pair(hash, self.c2.native_hash());
        hash_size_t_pair(hash, usize::from(self.mask))
    }
}

impl<C: Serializer> Serializer for AAGraphCursor<C> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.c0.write(stream)?;
        self.c1.write(stream)?;
        self.c2.write(stream)?;
        self.mask.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            c0: C::read(stream)?,
            c1: C::read(stream)?,
            c2: C::read(stream)?,
            mask: u8::read(stream)?,
        })
    }
}
