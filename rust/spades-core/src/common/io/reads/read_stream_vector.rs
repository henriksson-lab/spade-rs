// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::ops::{Index, IndexMut};
use std::slice;
use std::vec;

use super::read_stream::ReadStream;

pub struct ReadStreamList<'a, T> {
    readers: Vec<ReadStream<'a, T>>,
}

impl<T> Default for ReadStreamList<'_, T> {
    fn default() -> Self {
        Self {
            readers: Vec::new(),
        }
    }
}

impl<'a, T> ReadStreamList<'a, T> {
    pub fn from_reader(reader: ReadStream<'a, T>) -> Self {
        Self {
            readers: vec![reader],
        }
    }

    pub fn back(&mut self) -> Option<&mut ReadStream<'a, T>> {
        self.readers.last_mut()
    }

    pub fn size(&self) -> usize {
        self.readers.len()
    }

    pub fn is_empty(&self) -> bool {
        self.readers.is_empty()
    }

    pub fn eof(&mut self) -> bool {
        for reader in &mut self.readers {
            if !reader.eof() {
                return false;
            }
        }
        true
    }

    pub fn iter(&self) -> slice::Iter<'_, ReadStream<'a, T>> {
        self.readers.iter()
    }

    pub fn iter_mut(&mut self) -> slice::IterMut<'_, ReadStream<'a, T>> {
        self.readers.iter_mut()
    }

    pub fn push_back(&mut self, reader: ReadStream<'a, T>) {
        self.readers.push(reader);
    }

    pub fn reset(&mut self) -> io::Result<()> {
        for reader in &mut self.readers {
            reader.reset()?;
        }
        Ok(())
    }

    pub fn close(&mut self) -> io::Result<()> {
        for reader in &mut self.readers {
            reader.close()?;
        }
        Ok(())
    }

    pub fn clear(&mut self) {
        self.readers.clear();
    }
}

impl<'a, T> Index<usize> for ReadStreamList<'a, T> {
    type Output = ReadStream<'a, T>;

    fn index(&self, index: usize) -> &Self::Output {
        &self.readers[index]
    }
}

impl<T> IndexMut<usize> for ReadStreamList<'_, T> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.readers[index]
    }
}

impl<'a, T> IntoIterator for ReadStreamList<'a, T> {
    type Item = ReadStream<'a, T>;
    type IntoIter = vec::IntoIter<Self::Item>;

    fn into_iter(self) -> Self::IntoIter {
        self.readers.into_iter()
    }
}

impl<'r, 'a, T> IntoIterator for &'r ReadStreamList<'a, T> {
    type Item = &'r ReadStream<'a, T>;
    type IntoIter = slice::Iter<'r, ReadStream<'a, T>>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'r, 'a, T> IntoIterator for &'r mut ReadStreamList<'a, T> {
    type Item = &'r mut ReadStream<'a, T>;
    type IntoIter = slice::IterMut<'r, ReadStream<'a, T>>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}
