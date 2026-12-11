// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.
// Original header by vyahhi, licensed under GPL version 2 or later.

use std::ffi::CStr;
use std::fmt;
use std::io::{Read, Write};
use std::mem::size_of;
use std::ops::{BitAnd, BitOr, Not, Shl, Shr};

use bytemuck::{Pod, cast_slice, cast_slice_mut};
use xxhash_rust::xxh3::xxh3_64_with_seed;

use super::nucl::{complement, dignucl, is_dignucl, is_nucl, nucl};
use super::seq_common::SeqElementType;
use crate::common::math::log::log;

/// An unsigned storage word for a packed sequence.
pub trait SeqWord:
    Pod
    + Eq
    + BitAnd<Output = Self>
    + BitOr<Output = Self>
    + Not<Output = Self>
    + Shl<usize, Output = Self>
    + Shr<usize, Output = Self>
{
    const ZERO: Self;
    const THREE: Self;

    fn from_nucl(nucl: u8) -> Self;
    fn from_mask(mask: u128) -> Self;
    fn to_nucl(self) -> u8;
}

macro_rules! impl_seq_word {
    ($($word:ty),+ $(,)?) => {
        $(
            impl SeqWord for $word {
                const ZERO: Self = 0;
                const THREE: Self = 3;

                #[inline]
                fn from_nucl(nucl: u8) -> Self {
                    // Preserve promotion of signed C++ char to an unsigned word.
                    (nucl as i8) as Self
                }

                #[inline]
                fn from_mask(mask: u128) -> Self {
                    mask as Self
                }

                #[inline]
                fn to_nucl(self) -> u8 {
                    self as u8
                }
            }
        )+
    };
}

impl_seq_word!(u8, u16, u32, u64, u128, usize);

/// A byte source whose bases can be ASCII nucleotides or two-bit codes.
pub trait SequenceSource {
    fn len(&self) -> usize;
    fn get(&self, index: usize) -> u8;

    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl SequenceSource for [u8] {
    fn len(&self) -> usize {
        <[u8]>::len(self)
    }

    fn get(&self, index: usize) -> u8 {
        self[index]
    }
}

impl SequenceSource for CStr {
    fn len(&self) -> usize {
        self.to_bytes().len()
    }

    fn get(&self, index: usize) -> u8 {
        self.to_bytes()[index]
    }
}

/// An inline packed sequence of `N` bases stored in `WORDS` words.
///
/// `WORDS` must equal `N.div_ceil(size_of::<T>() * 4)`. It is explicit
/// because the array length cannot use arithmetic on generic parameters.
#[repr(transparent)]
#[derive(Clone, Copy)]
pub struct Seq<const N: usize, const WORDS: usize, T = SeqElementType> {
    data: [T; WORDS],
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Seq<N, WORDS, T> {
    pub const T_BITS: usize = size_of::<T>() << 3;
    pub const T_NUCL: usize = Self::T_BITS >> 1;
    pub const T_NUCL_BITS: usize = log(Self::T_NUCL, 2);
    pub const DATA_SIZE: usize = (N + Self::T_NUCL - 1) >> Self::T_NUCL_BITS;
    pub const TOTAL_BYTES: usize = size_of::<T>() * Self::DATA_SIZE;

    const NUCLS_REMAIN: usize = N & (Self::T_NUCL - 1);
    const MASK_FOR_LAST_BUCKET: u128 = (1_u128 << (Self::NUCLS_REMAIN << 1)) - 1;

    pub const fn get_data_size(size: usize) -> usize {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(size == N);
        let _ = size;
        (N + Self::T_NUCL - 1) >> Self::T_NUCL_BITS
    }

    pub const fn new() -> Self {
        const { assert!(WORDS == Self::DATA_SIZE) };
        Self {
            data: [T::ZERO; WORDS],
        }
    }

    fn init(&mut self, s: &CStr) {
        let s = s.to_bytes_with_nul();
        let mut data = T::ZERO;
        let mut cnt = 0;
        let mut cur = 0;
        for &c in &s[..N] {
            data = data | (T::from_nucl(dignucl(c)) << cnt);
            cnt += 2;
            if cnt == Self::T_BITS {
                self.data[cur] = data;
                cur += 1;
                cnt = 0;
                data = T::ZERO;
            }
        }
        if cnt != 0 {
            self.data[cur] = data;
        }
        debug_assert!(s[N] == 0);
    }

    /// Matches C++ `Seq(const char*)`.
    pub fn from_c_str(s: &CStr) -> Self {
        let mut result = Self::new();
        result.init(s);
        result
    }

    /// Matches C++ `Seq(T*)`.
    pub fn from_data(data_array: &[T]) -> Self {
        let mut result = Self::new();
        result.data.copy_from_slice(&data_array[..WORDS]);
        result
    }

    /// Matches C++ `Seq(unsigned, const T*)`.
    pub fn from_const_data(_tag: u32, data_array: &[T]) -> Self {
        Self::from_data(data_array)
    }

    /// Matches the C++ templated constructor from a sequence-like input.
    /// Byte slices include their full length even in raw digital mode.
    pub fn from_sequence(
        s: &(impl SequenceSource + ?Sized),
        offset: usize,
        number_to_read: usize,
        raw: bool,
    ) -> Self {
        let mut result = Self::new();
        if s.is_empty() {
            return result;
        }
        debug_assert!(offset < s.len());
        debug_assert!(is_dignucl(s.get(offset)) || is_nucl(s.get(offset)));
        if !raw {
            debug_assert!(offset + number_to_read <= s.len());
        }

        let digit_str = is_dignucl(s.get(offset));
        let mut data = T::ZERO;
        let mut cnt = 0;
        let mut cur = 0;

        for i in 0..number_to_read {
            let c = s.get(offset + i);
            let c = if digit_str { c } else { dignucl(c) };
            data = data | (T::from_nucl(c) << cnt);
            cnt += 2;

            if cnt == Self::T_BITS {
                result.data[cur] = data;
                cur += 1;
                cnt = 0;
                data = T::ZERO;
            }
        }

        if cnt != 0 {
            result.data[cur] = data;
            cur += 1;
        }
        result.data[cur..].fill(T::ZERO);
        result
    }

    #[inline]
    pub fn get(&self, i: usize) -> u8 {
        ((self.data[i >> Self::T_NUCL_BITS] >> ((i & (Self::T_NUCL - 1)) << 1)) & T::THREE)
            .to_nucl()
    }

    pub fn reverse_complement(&self) -> Self {
        let mut res = *self;
        for i in 0..(N >> 1) {
            let front = complement(res.get(i));
            let end = complement(res.get(N - 1 - i));
            res.set(i, end);
            res.set(N - 1 - i, front);
        }
        if N & 1 == 1 {
            res.set(N >> 1, complement(res.get(N >> 1)));
        }
        res
    }

    pub fn shift_left(&self, mut c: u8) -> Self {
        if is_nucl(c) {
            c = dignucl(c);
        }
        let mut res = *self;
        let data = &mut res.data;
        if WORDS != 0 {
            let mut rm = data[WORDS - 1] & T::THREE;
            let last_nucl_shift = ((N + Self::T_NUCL - 1) & (Self::T_NUCL - 1)) << 1;
            data[WORDS - 1] = (data[WORDS - 1] >> 2) | (T::from_nucl(c) << last_nucl_shift);

            if WORDS >= 2 {
                for i in (0..WORDS - 1).rev() {
                    let new_rm = data[i] & T::THREE;
                    data[i] = (data[i] >> 2) | (rm << (Self::T_BITS - 2));
                    rm = new_rm;
                }
            }
        }
        res
    }

    pub fn push_back<const OUT_N: usize, const OUT_WORDS: usize>(
        &self,
        mut c: u8,
    ) -> Seq<OUT_N, OUT_WORDS, T> {
        const { assert!(OUT_N == N + 1) };
        if is_nucl(c) {
            c = dignucl(c);
        }
        let mut result = Seq::<OUT_N, OUT_WORDS, T>::new();
        result.data[..WORDS].copy_from_slice(&self.data);
        result.data[OUT_WORDS - 1] =
            result.data[OUT_WORDS - 1] | (T::from_nucl(c) << ((N & (Self::T_NUCL - 1)) << 1));
        result
    }

    pub fn push_front<const OUT_N: usize, const OUT_WORDS: usize>(
        &self,
        mut c: u8,
    ) -> Seq<OUT_N, OUT_WORDS, T> {
        const { assert!(OUT_N == N + 1) };
        if is_nucl(c) {
            c = dignucl(c);
        }
        debug_assert!(is_dignucl(c));
        let mut result = Seq::<OUT_N, OUT_WORDS, T>::new();

        if WORDS == 0 {
            result.data[0] = T::from_nucl(c);
            return result;
        }
        if OUT_WORDS > WORDS {
            result.data[WORDS] = (self.data[WORDS - 1] >> (Self::T_BITS - 2)) & T::THREE;
        }

        let mut rm = T::from_nucl(c);
        for i in 0..WORDS {
            let new_rm = (self.data[i] >> (Self::T_BITS - 2)) & T::THREE;
            result.data[i] = (self.data[i] << 2) | rm;
            rm = new_rm;
        }

        result
    }

    pub fn shift_right(&self, mut c: u8) -> Self {
        if is_nucl(c) {
            c = dignucl(c);
        }
        #[cfg(feature = "expensive-checks")]
        debug_assert!(is_dignucl(c));
        let mut res = *self;
        let mut rm = T::from_nucl(c);
        for i in 0..WORDS {
            let new_rm = (res.data[i] >> (Self::T_BITS - 2)) & T::THREE;
            res.data[i] = (res.data[i] << 2) | rm;
            rm = new_rm;
        }
        if Self::NUCLS_REMAIN != 0 {
            res.data[WORDS - 1] = res.data[WORDS - 1] & T::from_mask(Self::MASK_FOR_LAST_BUCKET);
        }
        res
    }

    #[inline]
    pub fn set(&mut self, i: usize, c: u8) {
        let word = &mut self.data[i >> Self::T_NUCL_BITS];
        let shift = (i & (Self::T_NUCL - 1)) << 1;
        *word = (*word & !(T::THREE << shift)) | (T::from_nucl(c) << shift);
    }

    pub fn str(&self) -> String {
        let mut res = String::with_capacity(N);
        for i in 0..N {
            res.push(char::from(nucl(self.get(i))));
        }
        res
    }

    pub const fn size() -> usize {
        N
    }

    pub fn copy_data(&self, dst: &mut [u8]) {
        dst[..Self::TOTAL_BYTES].copy_from_slice(cast_slice(&self.data));
    }

    pub fn bin_read_into(file: &mut impl Read, seq: &mut Self) -> bool {
        file.read_exact(cast_slice_mut(&mut seq.data)).is_ok()
    }

    pub fn bin_write_from(file: &mut impl Write, seq: &Self) -> bool {
        file.write_all(cast_slice(&seq.data)).is_ok()
    }

    pub fn bin_read(&mut self, file: &mut impl Read) -> bool {
        Self::bin_read_into(file, self)
    }

    pub fn bin_write(&self, file: &mut impl Write) -> bool {
        Self::bin_write_from(file, self)
    }

    pub fn start<const OUT_N: usize, const OUT_WORDS: usize, OutT: SeqWord>(
        &self,
    ) -> Seq<OUT_N, OUT_WORDS, OutT> {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(OUT_N <= N);
        Seq::from_sequence(self, 0, OUT_N, false)
    }

    pub fn end<const OUT_N: usize, const OUT_WORDS: usize, OutT: SeqWord>(
        &self,
    ) -> Seq<OUT_N, OUT_WORDS, OutT> {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(OUT_N <= N);
        Seq::from_sequence(self, N - OUT_N, OUT_N, false)
    }

    pub fn data(&self) -> &[T; WORDS] {
        &self.data
    }

    pub const fn data_size(&self) -> usize {
        Self::DATA_SIZE
    }

    pub fn last(&self) -> u8 {
        self.get(N - 1)
    }

    pub fn first(&self) -> u8 {
        self.get(0)
    }

    pub fn get_hash_data(data: &[T], seed: u64) -> usize {
        xxh3_64_with_seed(cast_slice(data), seed) as usize
    }

    pub fn get_hash(&self, seed: u64) -> usize {
        Self::get_hash_data(&self.data, seed)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Default for Seq<N, WORDS, T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> SequenceSource for Seq<N, WORDS, T> {
    fn len(&self) -> usize {
        Self::size()
    }

    fn get(&self, index: usize) -> u8 {
        Seq::get(self, index)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Not for Seq<N, WORDS, T> {
    type Output = Self;

    fn not(self) -> Self::Output {
        self.reverse_complement()
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Shl<u8> for Seq<N, WORDS, T> {
    type Output = Self;

    fn shl(self, c: u8) -> Self::Output {
        self.shift_left(c)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Shr<u8> for Seq<N, WORDS, T> {
    type Output = Self;

    fn shr(self, c: u8) -> Self::Output {
        self.shift_right(c)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> PartialEq for Seq<N, WORDS, T> {
    fn eq(&self, other: &Self) -> bool {
        self.data == other.data
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> Eq for Seq<N, WORDS, T> {}

/// Matches C++ `Seq::hash`.
pub struct SeqHash;

impl SeqHash {
    pub fn hash<const N: usize, const WORDS: usize, T: SeqWord>(
        seq: &Seq<N, WORDS, T>,
        seed: u64,
    ) -> usize {
        seq.get_hash(seed)
    }

    pub fn hash_data<const N: usize, const WORDS: usize, T: SeqWord>(
        data: &[T],
        seed: u64,
    ) -> usize {
        Seq::<N, WORDS, T>::get_hash_data(data, seed)
    }
}

/// Matches C++ `Seq::equal_to`.
pub struct SeqEqualTo;

impl SeqEqualTo {
    pub fn equal<const N: usize, const WORDS: usize, T: SeqWord>(
        l: &Seq<N, WORDS, T>,
        r: &Seq<N, WORDS, T>,
    ) -> bool {
        r == l
    }
}

/// Matches C++ `Seq::less2`.
pub struct SeqLess2;

impl SeqLess2 {
    pub fn less<const N: usize, const WORDS: usize, T: SeqWord>(
        l: &Seq<N, WORDS, T>,
        r: &Seq<N, WORDS, T>,
    ) -> bool {
        for i in 0..N {
            if l.get(i) != r.get(i) {
                return l.get(i) < r.get(i);
            }
        }
        false
    }
}

/// Matches C++ `Seq::less2_fast`.
pub struct SeqLess2Fast;

impl SeqLess2Fast {
    pub fn less<const N: usize, const WORDS: usize, T: SeqWord>(
        l: &Seq<N, WORDS, T>,
        r: &Seq<N, WORDS, T>,
    ) -> bool {
        cast_slice::<T, u8>(&l.data) < cast_slice::<T, u8>(&r.data)
    }
}

impl<const N: usize, const WORDS: usize, T: SeqWord> fmt::Display for Seq<N, WORDS, T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.str())
    }
}
