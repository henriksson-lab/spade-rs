// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::collections::HashMap;
use std::collections::hash_map::{Iter, RandomState};
use std::hash::{BuildHasher, Hash};

pub struct Bag<T, S = RandomState> {
    data: HashMap<T, usize, S>,
    size: usize,
}

impl<T, S: Default> Bag<T, S> {
    pub fn new() -> Self {
        Self {
            data: HashMap::with_hasher(S::default()),
            size: 0,
        }
    }
}

impl<T, S: Default> Default for Bag<T, S> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T, S> Bag<T, S> {
    pub fn clear(&mut self) {
        self.data.clear();
        self.size = 0;
    }

    pub fn iter(&self) -> Iter<'_, T, usize> {
        self.data.iter()
    }

    pub fn size(&self) -> usize {
        self.size
    }
}

impl<T: Eq + Hash, S: BuildHasher> Bag<T, S> {
    pub fn put_multiple(&mut self, value: &T, multiplicity: usize)
    where
        T: Clone,
    {
        assert!(multiplicity > 0);
        if let Some(count) = self.data.get_mut(value) {
            *count = count.wrapping_add(multiplicity);
        } else {
            self.data.insert(value.clone(), multiplicity);
        }
        self.size = self.size.wrapping_add(multiplicity);
    }

    pub fn put(&mut self, value: &T)
    where
        T: Clone,
    {
        self.put_multiple(value, 1);
    }

    pub fn take_multiple(&mut self, value: &T, multiplicity: usize) -> bool {
        assert!(multiplicity > 0);
        let Some(count) = self.data.get_mut(value) else {
            return false;
        };
        let have = *count;
        if have < multiplicity {
            self.data.remove(value);
            self.size = self.size.wrapping_sub(have);
            false
        } else if have == multiplicity {
            self.data.remove(value);
            self.size = self.size.wrapping_sub(have);
            true
        } else {
            *count -= multiplicity;
            self.size = self.size.wrapping_sub(multiplicity);
            true
        }
    }

    pub fn take(&mut self, value: &T) -> bool {
        self.take_multiple(value, 1)
    }

    pub fn mult(&self, value: &T) -> usize {
        self.data.get(value).copied().unwrap_or(0)
    }
}

impl<'a, T, S> IntoIterator for &'a Bag<T, S> {
    type Item = (&'a T, &'a usize);
    type IntoIter = Iter<'a, T, usize>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
