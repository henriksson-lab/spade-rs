// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;

use super::cursor::Cursor;

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct ReversedGraphCursor<C>(pub C);

impl<C: Cursor> Cursor for ReversedGraphCursor<C> {
    type Context = C::Context;

    fn letter(self, context: &Self::Context) -> u8 {
        self.0.letter(context)
    }

    fn is_empty(self) -> bool {
        self.0.is_empty()
    }

    fn next(self, context: &Self::Context) -> Vec<Self> {
        self.0.prev(context).into_iter().map(Self).collect()
    }

    fn prev(self, context: &Self::Context) -> Vec<Self> {
        self.0.next(context).into_iter().map(Self).collect()
    }
}

impl<C: fmt::Display> fmt::Display for ReversedGraphCursor<C> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(out)
    }
}
