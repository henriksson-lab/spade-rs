// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ops::Index;

#[derive(Default)]
pub struct History {
    entries: Vec<String>,
}

impl History {
    pub fn add_entry(&mut self, entry: impl Into<String>) {
        self.entries.push(entry.into());
    }

    pub fn set_entry(&mut self, index: usize, entry: impl Into<String>) -> Option<()> {
        *self.entries.get_mut(index)? = entry.into();
        Some(())
    }

    pub fn size(&self) -> usize {
        self.entries.len()
    }

    pub fn front(&self) -> Option<&str> {
        self.entries.first().map(String::as_str)
    }

    pub fn back(&self) -> Option<&str> {
        self.entries.last().map(String::as_str)
    }

    pub fn previous(&self, distance: usize) -> Option<&str> {
        let index = self.entries.len().checked_sub(distance)?;
        self.entries.get(index).map(String::as_str)
    }

    pub fn suffix(&self, count: usize) -> &[String] {
        &self.entries[self.entries.len().saturating_sub(count)..]
    }
}

impl Index<usize> for History {
    type Output = str;

    fn index(&self, index: usize) -> &Self::Output {
        &self.entries[index]
    }
}
