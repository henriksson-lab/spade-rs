// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::borrow::Borrow;
use std::collections::HashMap;
use std::hash::Hash;
use std::ops::Index;

pub struct IdMapper<T> {
    id_map: HashMap<usize, T>,
    back_map: HashMap<T, usize>,
}

impl<T> Default for IdMapper<T> {
    fn default() -> Self {
        Self {
            id_map: HashMap::new(),
            back_map: HashMap::new(),
        }
    }
}

impl<T: Eq + Hash> IdMapper<T> {
    pub fn map(&mut self, from: T, to: usize)
    where
        T: Clone,
    {
        self.id_map.entry(to).or_insert_with(|| from.clone());
        self.back_map.entry(from).or_insert(to);
    }

    pub fn index_of(&self, id: &T) -> usize {
        self.find_index(id).expect("no mapped id")
    }

    pub fn find_index<Q>(&self, id: &Q) -> Option<usize>
    where
        T: Borrow<Q>,
        Q: Eq + Hash + ?Sized,
    {
        self.back_map.get(id).copied()
    }

    pub fn count(&self, id: usize) -> bool {
        self.id_map.contains_key(&id)
    }

    pub fn size(&self) -> usize {
        self.id_map.len()
    }
}

impl<T> Index<usize> for IdMapper<T> {
    type Output = T;

    fn index(&self, id: usize) -> &Self::Output {
        self.id_map
            .get(&id)
            .unwrap_or_else(|| panic!("no mapped id for {id}"))
    }
}
