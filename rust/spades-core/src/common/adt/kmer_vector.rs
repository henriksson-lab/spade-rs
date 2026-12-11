// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::marker::PhantomData;
use std::mem::size_of;
use std::ops::{Index, IndexMut};

use crate::common::sequence::rtseq::RuntimeSeq;
use crate::common::sequence::seq::{Seq, SeqWord};

use super::array_vector::{
    ArrayVector, ArrayVectorIterator, ArrayVectorIteratorMut, ArrayVectorMut,
};

pub trait PackedKmer {
    type Word: Copy;

    fn get_data_size(k: usize) -> usize;
    fn data(&self) -> &[Self::Word];
}

impl<const N: usize, const WORDS: usize, T: SeqWord> PackedKmer for Seq<N, WORDS, T> {
    type Word = T;

    fn get_data_size(k: usize) -> usize {
        Self::get_data_size(k)
    }

    fn data(&self) -> &[Self::Word] {
        self.data()
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> PackedKmer
    for RuntimeSeq<MAX_N, WORDS, T>
{
    type Word = T;

    fn get_data_size(k: usize) -> usize {
        Self::get_data_size(k)
    }

    fn data(&self) -> &[Self::Word] {
        self.data()
    }
}

/// Contiguous packed records with a common width measured in storage words.
pub struct KmerVector<S: PackedKmer> {
    k: usize,
    capacity: usize,
    el_size: usize,
    storage: Vec<S::Word>,
    sequence: PhantomData<fn() -> S>,
}

impl<S: PackedKmer> KmerVector<S> {
    pub fn new(k: usize, capacity: usize) -> Self {
        let capacity = capacity.max(1);
        let el_size = S::get_data_size(k);
        assert!(el_size > 0);
        let words = capacity
            .checked_mul(el_size)
            .expect("k-mer vector capacity overflow");
        Self {
            k,
            capacity,
            el_size,
            storage: Vec::with_capacity(words),
            sequence: PhantomData,
        }
    }

    pub fn push_back(&mut self, words: &[S::Word]) {
        let record = &words[..self.el_size];
        if self.capacity == self.size() {
            self.reserve(
                self.capacity
                    .checked_mul(2)
                    .expect("k-mer vector capacity overflow"),
            );
        }
        self.storage.extend_from_slice(record);
    }

    pub fn push_sequence(&mut self, sequence: &S) {
        self.push_back(sequence.data());
    }

    pub fn reserve(&mut self, amount: usize) {
        if self.capacity < amount {
            let words = amount
                .checked_mul(self.el_size)
                .expect("k-mer vector capacity overflow");
            self.storage.reserve_exact(words - self.storage.len());
            self.capacity = amount;
        }
    }

    pub fn clear(&mut self) {
        self.storage.clear();
    }

    pub fn shrink(&mut self, size: usize) {
        assert!(size <= self.size());
        self.storage.truncate(size * self.el_size);
    }

    pub fn shrink_to_fit(&mut self) {
        self.capacity = self.size().max(1);
        self.storage.shrink_to(self.capacity * self.el_size);
    }

    pub fn array_vector(&self) -> ArrayVector<'_, S::Word> {
        ArrayVector::new(&self.storage, self.size(), self.el_size)
    }

    pub fn array_vector_mut(&mut self) -> ArrayVectorMut<'_, S::Word> {
        let size = self.size();
        ArrayVectorMut::new(&mut self.storage, size, self.el_size)
    }

    pub fn iter(&self) -> ArrayVectorIterator<'_, S::Word> {
        self.array_vector().iter()
    }

    pub fn iter_mut(&mut self) -> ArrayVectorIteratorMut<'_, S::Word> {
        self.array_vector_mut().into_iter()
    }

    pub fn back(&self) -> Option<&[S::Word]> {
        self.iter().next_back()
    }

    pub fn back_mut(&mut self) -> Option<&mut [S::Word]> {
        self.iter_mut().next_back()
    }

    pub fn data(&self) -> &[S::Word] {
        &self.storage
    }

    pub fn data_mut(&mut self) -> &mut [S::Word] {
        &mut self.storage
    }

    pub fn size(&self) -> usize {
        self.storage.len() / self.el_size
    }

    pub fn el_size(&self) -> usize {
        self.el_size
    }

    pub fn el_data_size(&self) -> usize {
        self.el_size * size_of::<S::Word>()
    }

    pub fn capacity(&self) -> usize {
        self.capacity
    }
}

impl<S: PackedKmer> Clone for KmerVector<S> {
    fn clone(&self) -> Self {
        let mut result = Self::new(self.k, self.capacity);
        result.storage.extend_from_slice(&self.storage);
        result
    }
}

impl<S: PackedKmer> Index<usize> for KmerVector<S> {
    type Output = [S::Word];

    fn index(&self, index: usize) -> &Self::Output {
        self.array_vector()
            .get(index)
            .expect("k-mer index is out of bounds")
    }
}

impl<S: PackedKmer> IndexMut<usize> for KmerVector<S> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        assert!(index < self.size(), "k-mer index is out of bounds");
        let begin = index * self.el_size;
        &mut self.storage[begin..begin + self.el_size]
    }
}
