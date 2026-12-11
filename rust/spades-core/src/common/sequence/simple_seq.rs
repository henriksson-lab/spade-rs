// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.
// Original header created by andrey on July 23, 2012.

use std::fmt;
use std::mem::size_of;

use bytemuck::cast_slice;
use xxhash_rust::xxh3::xxh3_64_with_seed;

use super::nucl::nucl;
use super::seq::SeqWord;
use super::seq_common::SeqElementType;
use crate::common::math::log::log;

/// A packed sequence with a compile-time length.
///
/// `WORDS` must equal `N.div_ceil(size_of::<T>() * 4)`.
#[repr(transparent)]
#[derive(Clone, Copy)]
pub struct SimpleSeq<const N: usize, const WORDS: usize, T = SeqElementType> {
    data: [T; WORDS],
}

impl<const N: usize, const WORDS: usize, T: SeqWord> SimpleSeq<N, WORDS, T> {
    pub const T_BITS: usize = size_of::<T>() << 3;
    pub const T_NUCL: usize = Self::T_BITS >> 1;
    pub const T_NUCL_BITS: usize = log(Self::T_NUCL, 2);
    pub const DATA_SIZE: usize = (N + Self::T_NUCL - 1) >> Self::T_NUCL_BITS;
    pub const TOTAL_BYTES: usize = size_of::<T>() * Self::DATA_SIZE;

    pub const fn new() -> Self {
        const { assert!(WORDS == Self::DATA_SIZE) };
        Self {
            data: [T::ZERO; WORDS],
        }
    }

    /// Matches C++ `SimpleSeq(T*)`.
    pub fn from_data(data_array: &[T]) -> Self {
        let mut result = Self::new();
        result.data.copy_from_slice(&data_array[..WORDS]);
        result
    }

    #[inline]
    pub fn get(&self, i: usize) -> u8 {
        ((self.data[i >> Self::T_NUCL_BITS] >> ((i & (Self::T_NUCL - 1)) << 1)) & T::THREE)
            .to_nucl()
    }

    pub fn str(&self) -> String {
        let mut res = String::with_capacity(N);
        for i in 0..N {
            res.push(char::from(nucl(self.get(i))));
        }
        res
    }

    pub fn copy_data(&self, dst: &mut [u8]) {
        dst[..Self::TOTAL_BYTES].copy_from_slice(cast_slice(&self.data));
    }

    pub fn get_hash_data(data: &[T], seed: u32) -> usize {
        xxh3_64_with_seed(cast_slice(data), u64::from(seed)) as usize
    }

    pub fn get_hash(&self, seed: u32) -> usize {
        Self::get_hash_data(&self.data, seed)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Default for SimpleSeq<N, WORDS, T> {
    fn default() -> Self {
        Self::new()
    }
}

/// Matches C++ `SimpleSeq::hash`.
pub struct SimpleSeqHash;

impl SimpleSeqHash {
    pub fn hash<const N: usize, const WORDS: usize, T: SeqWord>(
        seq: &SimpleSeq<N, WORDS, T>,
        seed: u32,
    ) -> usize {
        seq.get_hash(seed)
    }

    pub fn hash_data<const N: usize, const WORDS: usize, T: SeqWord>(
        data: &[T],
        seed: u32,
    ) -> usize {
        SimpleSeq::<N, WORDS, T>::get_hash_data(data, seed)
    }
}

/// Matches C++ `SimpleSeq::equal_to`.
pub struct SimpleSeqEqualTo;

impl SimpleSeqEqualTo {
    pub fn equal<const N: usize, const WORDS: usize, T: SeqWord>(
        l: &SimpleSeq<N, WORDS, T>,
        r: &SimpleSeq<N, WORDS, T>,
    ) -> bool {
        l.data == r.data
    }
}

/// Matches C++ `SimpleSeq::less2`.
pub struct SimpleSeqLess2;

impl SimpleSeqLess2 {
    pub fn less<const N: usize, const WORDS: usize, T: SeqWord>(
        l: &SimpleSeq<N, WORDS, T>,
        r: &SimpleSeq<N, WORDS, T>,
    ) -> i32 {
        for i in 0..N {
            if l.get(i) != r.get(i) {
                return i32::from(l.get(i) < r.get(i));
            }
        }
        0
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> fmt::Display for SimpleSeq<N, WORDS, T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.str())
    }
}
