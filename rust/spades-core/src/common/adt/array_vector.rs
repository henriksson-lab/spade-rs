// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::mem::{size_of, size_of_val};
use std::ops::{Index, IndexMut};
use std::slice::{ChunksExact, ChunksExactMut};

pub type ArrayReference<'a, T> = &'a mut [T];
pub type ArrayConstReference<'a, T> = &'a [T];
pub type ArrayVectorIterator<'a, T> = ChunksExact<'a, T>;
pub type ArrayVectorIteratorMut<'a, T> = ChunksExactMut<'a, T>;

/// One owned fixed-width record formerly represented by `array`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Array<T> {
    data: Box<[T]>,
}

impl<T> Array<T> {
    pub fn from_boxed_slice(data: Box<[T]>) -> Self {
        Self { data }
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn data_size(&self) -> usize {
        size_of_val(self.data())
    }

    pub fn data(&self) -> &[T] {
        &self.data
    }

    pub fn data_mut(&mut self) -> &mut [T] {
        &mut self.data
    }
}

impl<T: Copy> Array<T> {
    pub fn from_slice(data: &[T]) -> Self {
        Self::from_boxed_slice(data.into())
    }

    pub fn assign(&mut self, data: &[T]) {
        self.data.copy_from_slice(data);
    }
}

impl<T> AsRef<[T]> for Array<T> {
    fn as_ref(&self) -> &[T] {
        self.data()
    }
}

/// A read-only view over the active records of a contiguous word buffer.
pub struct ArrayVector<'a, T> {
    data: &'a [T],
    size: usize,
    element_size: usize,
}

impl<'a, T> ArrayVector<'a, T> {
    pub fn new(data: &'a [T], size: usize, element_size: usize) -> Self {
        assert!(element_size > 0 && size <= data.len() / element_size);
        Self {
            data,
            size,
            element_size,
        }
    }

    pub fn get(&self, index: usize) -> Option<ArrayConstReference<'a, T>> {
        if index < self.size {
            let begin = index * self.element_size;
            Some(&self.data[begin..begin + self.element_size])
        } else {
            None
        }
    }

    pub fn iter(&self) -> ArrayVectorIterator<'a, T> {
        self.data[..self.size * self.element_size].chunks_exact(self.element_size)
    }

    pub fn size(&self) -> usize {
        self.size
    }

    pub fn element_size(&self) -> usize {
        self.element_size
    }

    pub fn element_data_size(&self) -> usize {
        self.element_size * size_of::<T>()
    }

    pub fn data(&self) -> &'a [T] {
        self.data
    }

    pub fn set_size(&mut self, size: usize) {
        assert!(size <= self.data.len() / self.element_size);
        self.size = size;
    }

    pub fn set_data(&mut self, data: &'a [T]) {
        assert!(self.size <= data.len() / self.element_size);
        self.data = data;
    }
}

impl<T> Index<usize> for ArrayVector<'_, T> {
    type Output = [T];

    fn index(&self, index: usize) -> &Self::Output {
        self.get(index).expect("record index is out of bounds")
    }
}

impl<'a, T> IntoIterator for ArrayVector<'a, T> {
    type Item = ArrayConstReference<'a, T>;
    type IntoIter = ArrayVectorIterator<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// An exclusive view over the active records of a contiguous word buffer.
pub struct ArrayVectorMut<'a, T> {
    data: &'a mut [T],
    size: usize,
    element_size: usize,
}

impl<'a, T> ArrayVectorMut<'a, T> {
    pub fn new(data: &'a mut [T], size: usize, element_size: usize) -> Self {
        assert!(element_size > 0 && size <= data.len() / element_size);
        Self {
            data,
            size,
            element_size,
        }
    }

    pub fn as_const(&self) -> ArrayVector<'_, T> {
        ArrayVector::new(self.data, self.size, self.element_size)
    }

    pub fn get_mut(&mut self, index: usize) -> Option<ArrayReference<'_, T>> {
        if index < self.size {
            let begin = index * self.element_size;
            Some(&mut self.data[begin..begin + self.element_size])
        } else {
            None
        }
    }

    pub fn iter_mut(&mut self) -> ArrayVectorIteratorMut<'_, T> {
        self.data[..self.size * self.element_size].chunks_exact_mut(self.element_size)
    }

    pub fn data_mut(&mut self) -> &mut [T] {
        self.data
    }

    pub fn set_size(&mut self, size: usize) {
        assert!(size <= self.data.len() / self.element_size);
        self.size = size;
    }

    pub fn set_data(&mut self, data: &'a mut [T]) {
        assert!(self.size <= data.len() / self.element_size);
        self.data = data;
    }
}

impl<T> Index<usize> for ArrayVectorMut<'_, T> {
    type Output = [T];

    fn index(&self, index: usize) -> &Self::Output {
        self.as_const()
            .get(index)
            .expect("record index is out of bounds")
    }
}

impl<T> IndexMut<usize> for ArrayVectorMut<'_, T> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        self.get_mut(index).expect("record index is out of bounds")
    }
}

impl<'a, T> IntoIterator for ArrayVectorMut<'a, T> {
    type Item = ArrayReference<'a, T>;
    type IntoIter = ArrayVectorIteratorMut<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.data[..self.size * self.element_size].chunks_exact_mut(self.element_size)
    }
}

pub fn swap<T>(left: &mut [T], right: &mut [T]) {
    left.swap_with_slice(right);
}

pub fn array_less<T: PartialOrd>(left: &[T], right: &[T]) -> bool {
    left < right
}

pub fn array_equal_to<T: PartialEq>(left: &[T], right: &[T]) -> bool {
    left == right
}
