// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;

use super::cursor::Cursor;

#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct StringCursor {
    position: usize,
}

impl StringCursor {
    pub fn new(position: usize) -> Self {
        Self { position }
    }

    pub fn edge(self) -> usize {
        0
    }

    pub fn position(self) -> usize {
        self.position
    }
}

impl Default for StringCursor {
    fn default() -> Self {
        Self::new(usize::MAX)
    }
}

impl Cursor for StringCursor {
    type Context = [u8];

    fn letter(self, sequence: &Self::Context) -> u8 {
        sequence[self.position]
    }

    fn is_empty(self) -> bool {
        self.position == usize::MAX
    }

    fn prev(self, _: &Self::Context) -> Vec<Self> {
        self.position
            .checked_sub(1)
            .map(Self::new)
            .into_iter()
            .collect()
    }

    fn next(self, sequence: &Self::Context) -> Vec<Self> {
        if self.position == sequence.len().wrapping_sub(1) {
            Vec::new()
        } else {
            vec![Self::new(self.position.wrapping_add(1))]
        }
    }
}

impl fmt::Display for StringCursor {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_empty() {
            out.write_str("(@)")
        } else {
            write!(out, "({})", self.position)
        }
    }
}
