// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::io::binary::Serializer;
use std::io::{self, Read, Write};
use std::{collections::HashSet, fmt, marker::PhantomData};

use super::cursor::Cursor;
use super::utils::NativeCursorHash;

pub struct OptimizedRestrictedGraphCursorContext<'a, C: Cursor> {
    pub space: &'a HashSet<C>,
    pub context: &'a C::Context,
}

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct OptimizedRestrictedGraphCursor<'a, C> {
    pub inner: C,
    context_lifetime: PhantomData<&'a ()>,
}

impl<'a, C: Cursor> OptimizedRestrictedGraphCursor<'a, C> {
    pub fn new(inner: C) -> Self {
        Self {
            inner,
            context_lifetime: PhantomData,
        }
    }

    fn filter(cursors: Vec<C>, space: &HashSet<C>) -> Vec<Self> {
        cursors
            .into_iter()
            .filter(|cursor| space.contains(cursor))
            .map(Self::new)
            .collect()
    }
}

impl<'a, C: Cursor + 'a> Cursor for OptimizedRestrictedGraphCursor<'a, C>
where
    C::Context: 'a,
{
    type Context = OptimizedRestrictedGraphCursorContext<'a, C>;

    fn letter(self, context: &Self::Context) -> u8 {
        self.inner.letter(context.context)
    }

    fn is_empty(self) -> bool {
        self.inner.is_empty()
    }

    fn next(self, context: &Self::Context) -> Vec<Self> {
        Self::filter(self.inner.next(context.context), context.space)
    }

    fn prev(self, context: &Self::Context) -> Vec<Self> {
        Self::filter(self.inner.prev(context.context), context.space)
    }
}

impl<C: fmt::Display> fmt::Display for OptimizedRestrictedGraphCursor<'_, C> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.inner.fmt(out)
    }
}

pub fn make_optimized_restricted_cursor_context<'a, C: Cursor>(
    space: &'a HashSet<C>,
    context: &'a C::Context,
) -> OptimizedRestrictedGraphCursorContext<'a, C> {
    OptimizedRestrictedGraphCursorContext { space, context }
}

pub fn make_optimized_restricted_cursors<'a, C: Cursor>(
    cursors: &[C],
) -> Vec<OptimizedRestrictedGraphCursor<'a, C>> {
    cursors
        .iter()
        .copied()
        .map(OptimizedRestrictedGraphCursor::new)
        .collect()
}

impl<C: NativeCursorHash> NativeCursorHash for OptimizedRestrictedGraphCursor<'_, C> {
    fn native_hash(&self) -> usize {
        self.inner.native_hash()
    }
}

impl<C: Cursor + Serializer> Serializer for OptimizedRestrictedGraphCursor<'_, C> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.inner.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        C::read(stream).map(Self::new)
    }
}
