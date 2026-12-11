// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    marker::PhantomData,
    ops::{Index, IndexMut},
};

use crate::common::assembly_graph::core::graph::EdgeId;

pub trait IdMapKey: Copy {
    fn index(self) -> usize;
    fn from_index(index: usize) -> Self;
}

impl IdMapKey for EdgeId {
    fn index(self) -> usize {
        self.int_id() as usize
    }
    fn from_index(index: usize) -> Self {
        Self::new(index as u64)
    }
}

impl IdMapKey for u64 {
    fn index(self) -> usize {
        self as usize
    }
    fn from_index(index: usize) -> Self {
        index as Self
    }
}

#[derive(Clone)]
pub struct IdMap<V, K = u64> {
    data: Vec<V>,
    occupied: Vec<u64>,
    key: PhantomData<K>,
}

impl<V: Default, K> IdMap<V, K> {
    pub fn new(max_id: usize) -> Self {
        let data = std::iter::repeat_with(V::default).take(max_id).collect();
        Self {
            data,
            occupied: vec![0; max_id.div_ceil(u64::BITS as usize)],
            key: PhantomData,
        }
    }
}

impl<V, K: IdMapKey> IdMap<V, K> {
    pub fn at(&self, key: K) -> &V {
        &self.data[key.index()]
    }

    pub fn at_mut(&mut self, key: K) -> &mut V {
        &mut self.data[key.index()]
    }

    pub fn count(&self, key: K) -> bool {
        is_occupied(&self.occupied, key.index())
    }

    pub fn emplace(&mut self, key: K, value: V) -> (&mut V, bool) {
        let inserted = !self.count(key);
        if inserted {
            self[key] = value;
        }
        (self.at_mut(key), inserted)
    }

    pub fn iter(&self) -> impl Iterator<Item = (K, &V)> + '_ {
        self.data
            .iter()
            .enumerate()
            .filter(|&(index, _)| is_occupied(&self.occupied, index))
            .map(|(index, value)| (K::from_index(index), value))
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = (K, &mut V)> + '_ {
        let occupied = &self.occupied;
        self.data
            .iter_mut()
            .enumerate()
            .filter(|&(index, _)| is_occupied(occupied, index))
            .map(|(index, value)| (K::from_index(index), value))
    }
}

fn is_occupied(occupied: &[u64], index: usize) -> bool {
    let bits = u64::BITS as usize;
    occupied[index / bits] & (1_u64 << (index % bits)) != 0
}

impl<V, K: IdMapKey> Index<K> for IdMap<V, K> {
    type Output = V;

    fn index(&self, key: K) -> &V {
        self.at(key)
    }
}

impl<V, K: IdMapKey> IndexMut<K> for IdMap<V, K> {
    fn index_mut(&mut self, key: K) -> &mut V {
        let index = key.index();
        let bits = u64::BITS as usize;
        self.occupied[index / bits] |= 1_u64 << (index % bits);
        &mut self.data[index]
    }
}
