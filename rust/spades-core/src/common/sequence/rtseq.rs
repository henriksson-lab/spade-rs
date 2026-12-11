// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.
// Original header created by andrey on June 28, 2012.

use std::ffi::CStr;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::io::{Read, Write};
use std::mem::size_of;
use std::ops::{Not, Shl, ShlAssign, Shr, ShrAssign};

use bytemuck::{cast_slice, cast_slice_mut};
use xxhash_rust::xxh3::xxh3_64_with_seed;

use super::nucl::{complement, dignucl, is_dignucl, is_nucl, nucl};
use super::seq::{Seq, SeqWord, SequenceSource};
use super::seq_common::{MAX_TS, SeqElementType, UPPER_BOUND};
use super::simple_seq::SimpleSeq;
use crate::common::math::log::log;

const MAX_ITERATIONS: usize = log(u128::BITS as usize, 2);

/// A packed sequence with a runtime length and compile-time capacity.
///
/// `WORDS` must equal `MAX_N.div_ceil(size_of::<T>() * 4)`.
#[derive(Clone, Copy)]
pub struct RuntimeSeq<const MAX_N: usize, const WORDS: usize, T = SeqElementType> {
    data: [T; WORDS],
    size: usize,
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> RuntimeSeq<MAX_N, WORDS, T> {
    pub const T_BITS: usize = size_of::<T>() << 3;
    pub const T_NUCL: usize = Self::T_BITS >> 1;
    pub const T_NUCL_BITS: usize = log(Self::T_NUCL, 2);
    pub const ITERATIONS: usize = log(Self::T_BITS, 2);
    pub const DATA_SIZE: usize = Self::get_data_size(MAX_N);
    pub const TOTAL_BYTES: usize = size_of::<T>() * Self::DATA_SIZE;
    pub const MAX_SIZE: usize = MAX_N;

    const LEFT_MASKS: [u128; MAX_ITERATIONS] = Self::construct_left_masks();
    const RIGHT_MASKS: [u128; MAX_ITERATIONS] = Self::construct_right_masks();

    pub const fn construct_left_masks() -> [u128; MAX_ITERATIONS] {
        let word_mask = u128::MAX >> (u128::BITS as usize - Self::T_BITS);
        let mut result = [0; MAX_ITERATIONS];
        let mut i = 0;
        while i < Self::ITERATIONS {
            let shift = 1 << i;
            let mask = (1_u128 << shift) - 1;
            result[i] = mask << shift;
            let mut j = 0;
            while j < i {
                result[j] = (result[j] + (result[j] << shift)) & word_mask;
                j += 1;
            }
            i += 1;
        }
        result
    }

    pub const fn construct_right_masks() -> [u128; MAX_ITERATIONS] {
        let word_mask = u128::MAX >> (u128::BITS as usize - Self::T_BITS);
        let mut result = Self::construct_left_masks();
        let mut i = 0;
        while i < Self::ITERATIONS {
            result[i] = !result[i] & word_mask;
            i += 1;
        }
        result
    }

    pub fn fast_rc(&self) -> Self {
        let log_t_size = log(size_of::<T>(), 2) + 3;
        let mut res = Self::new(self.size());

        let bit_size = self.size << 1;
        let extra = bit_size & ((1 << log_t_size) - 1);
        let to_extra = Self::T_BITS - extra;
        let filled = bit_size >> log_t_size;
        let mut real_length = filled;
        if extra == 0 {
            for (i, j) in (0..filled).rev().enumerate() {
                res.data[i] = self.data[j];
            }
        } else {
            for (i, j) in (1..=filled).rev().enumerate() {
                res.data[i] = (self.data[j] << to_extra) | (self.data[j - 1] >> extra);
            }
            res.data[filled] = self.data[0] << to_extra;
            real_length += 1;
        }

        for word in &mut res.data[..real_length] {
            *word = !*word;
            for it in 1..Self::ITERATIONS {
                let shift = 1 << it;
                *word = ((*word & T::from_mask(Self::LEFT_MASKS[it])) >> shift)
                    | ((*word & T::from_mask(Self::RIGHT_MASKS[it])) << shift);
            }
        }

        if extra != 0 {
            let mask = T::from_mask((1_u128 << extra) - 1);
            res.data[real_length - 1] = res.data[real_length - 1] & mask;
        }
        res
    }

    pub const fn get_data_size(size: usize) -> usize {
        (size + Self::T_NUCL - 1) >> Self::T_NUCL_BITS
    }

    const fn nucls_remain(size: usize) -> usize {
        size & (Self::T_NUCL - 1)
    }

    const fn mask_for_last_bucket(size: usize) -> usize {
        let nr = Self::nucls_remain(size);
        if nr != 0 {
            ((1_u128 << (nr << 1)) - 1) as usize
        } else {
            usize::MAX
        }
    }

    fn init(&mut self, s: &CStr) {
        let s = s.to_bytes_with_nul();
        let mut data = T::ZERO;
        let mut cnt = 0;
        let mut cur = 0;
        for &c in &s[..self.size] {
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
            cur += 1;
        }
        self.data[cur..].fill(T::ZERO);
        debug_assert!(s[self.size] == 0);
    }

    // Kept as the counterpart of the upstream private bit-slot setter.
    #[allow(dead_code)]
    fn set(&mut self, i: usize, c: u8) {
        let word = &mut self.data[i >> Self::T_NUCL_BITS];
        let shift = (i & (Self::T_NUCL - 1)) << 1;
        *word = (*word & !(T::THREE << shift)) | (T::from_nucl(c) << shift);
    }

    pub const fn new(k: usize) -> Self {
        const { assert!(WORDS == Self::DATA_SIZE) };
        #[cfg(feature = "expensive-checks")]
        debug_assert!(k <= MAX_N);
        Self {
            data: [T::ZERO; WORDS],
            size: k,
        }
    }

    pub fn from_c_str(k: usize, s: &CStr) -> Self {
        let mut result = Self::new(k);
        result.init(s);
        result
    }

    pub fn from_const_data(k: usize, data_array: &[T]) -> Self {
        let mut result = Self::new(k);
        let data_size = Self::get_data_size(k);
        result.data[..data_size].copy_from_slice(&data_array[..data_size]);

        if Self::nucls_remain(k) != 0 {
            let mask = T::from_mask(Self::mask_for_last_bucket(k) as u128);
            result.data[data_size - 1] = result.data[data_size - 1] & mask;
        }
        result
    }

    pub fn from_data(k: usize, data_array: &mut [T]) -> Self {
        Self::from_const_data(k, data_array)
    }

    pub fn from_runtime_seq(k: usize, seq: &Self) -> Self {
        Self::from_const_data(k, seq.data())
    }

    pub fn from_seq<const N: usize, const SOURCE_WORDS: usize, SourceT: SeqWord>(
        seq: &Seq<N, SOURCE_WORDS, SourceT>,
        _tag: bool,
    ) -> Self {
        let mut result = Self::new(N);
        seq.copy_data(cast_slice_mut(&mut result.data));
        result
    }

    pub fn from_simple_seq<const N: usize, const SOURCE_WORDS: usize, SourceT: SeqWord>(
        seq: &SimpleSeq<N, SOURCE_WORDS, SourceT>,
        k: usize,
    ) -> Self {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(N <= MAX_N);
        let mut result = Self::new(k);
        seq.copy_data(cast_slice_mut(&mut result.data));
        result
    }

    pub fn from_sequence(k: usize, s: &(impl SequenceSource + ?Sized), offset: usize) -> Self {
        debug_assert!(k <= MAX_N);
        debug_assert!(k == 0 || is_dignucl(s.get(0)) || is_nucl(s.get(0)));
        debug_assert!(offset + k <= s.len());
        let digit_str = k == 0 || is_dignucl(s.get(0));

        let mut result = Self::new(k);
        let mut data = T::ZERO;
        let mut cnt = 0;
        let mut cur = 0;

        for i in 0..k {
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

    pub fn start(&self, k: usize) -> Self {
        Self::from_const_data(k, &self.data)
    }

    pub fn bin_read(&mut self, file: &mut impl Read) -> bool {
        let data_size = self.data_size();
        file.read_exact(cast_slice_mut(&mut self.data[..data_size]))
            .is_ok()
    }

    pub fn bin_write(&self, file: &mut impl Write) -> bool {
        file.write_all(cast_slice(&self.data[..self.data_size()]))
            .is_ok()
    }

    pub fn bin_read_into(file: &mut impl Read, seq: &mut Self) -> bool {
        seq.bin_read(file)
    }

    pub fn bin_write_from(file: &mut impl Write, seq: &Self) -> bool {
        seq.bin_write(file)
    }

    #[inline]
    pub fn get(&self, i: usize) -> u8 {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(i < self.size);
        ((self.data[i >> Self::T_NUCL_BITS] >> ((i & (Self::T_NUCL - 1)) << 1)) & T::THREE)
            .to_nucl()
    }

    pub fn is_minimal(&self) -> bool {
        for i in 0..self.size.div_ceil(2) {
            let front = self.get(i);
            let end = complement(self.get(self.size - 1 - i));
            if front != end {
                return front < end;
            }
        }
        true
    }

    pub fn get_minimal(&self) -> Self {
        if self.is_minimal() {
            return *self;
        }
        !*self
    }

    pub fn shift_left(&self, mut c: u8) -> Self {
        if is_nucl(c) {
            c = dignucl(c);
        }

        let mut res = *self;
        let data = &mut res.data;
        let data_size = self.data_size();
        if data_size != 0 {
            let mut rm = data[data_size - 1] & T::THREE;
            let last_nucl_shift = ((self.size + Self::T_NUCL - 1) & (Self::T_NUCL - 1)) << 1;
            data[data_size - 1] = (data[data_size - 1] >> 2) | (T::from_nucl(c) << last_nucl_shift);

            if data_size >= 2 {
                for i in (0..data_size - 1).rev() {
                    let new_rm = data[i] & T::THREE;
                    data[i] = (data[i] >> 2) | (rm << (Self::T_BITS - 2));
                    rm = new_rm;
                }
            }
        }
        res
    }

    pub fn shift_left_this(&mut self, mut c: u8) {
        if is_nucl(c) {
            c = dignucl(c);
        }

        let data_size = self.data_size();
        if data_size == 0 {
            return;
        }

        for i in 0..data_size - 1 {
            self.data[i] =
                (self.data[i] >> 2) | ((self.data[i + 1] & T::THREE) << (Self::T_BITS - 2));
        }

        let last_nucl_shift = ((self.size + Self::T_NUCL - 1) & (Self::T_NUCL - 1)) << 1;
        self.data[data_size - 1] =
            (self.data[data_size - 1] >> 2) | (T::from_nucl(c) << last_nucl_shift);
    }

    pub fn push_back(&self, mut c: u8) -> Self {
        if is_nucl(c) {
            c = dignucl(c);
        }
        let mut result = Self::new(self.size + 1);
        result.data.copy_from_slice(&self.data);

        let data_size = Self::get_data_size(self.size + 1);
        result.data[data_size - 1] = result.data[data_size - 1]
            | (T::from_nucl(c) << ((self.size & (Self::T_NUCL - 1)) << 1));
        result
    }

    pub fn push_back_this(&mut self, mut c: u8) {
        debug_assert!(self.size < MAX_N);
        if is_nucl(c) {
            c = dignucl(c);
        }
        self.size += 1;
        let data_size = self.data_size();
        self.data[data_size - 1] = self.data[data_size - 1]
            | (T::from_nucl(c) << (((self.size - 1) & (Self::T_NUCL - 1)) << 1));
    }

    pub fn push_front(&self, mut c: u8) -> Self {
        debug_assert!(self.size < MAX_N);
        if is_nucl(c) {
            c = dignucl(c);
        }
        debug_assert!(is_dignucl(c));
        let mut res = Self::new(self.size + 1);

        let data_size = res.data_size();
        let mut rm = T::from_nucl(c);
        for i in 0..data_size {
            let new_rm = (self.data[i] >> (Self::T_BITS - 2)) & T::THREE;
            res.data[i] = (self.data[i] << 2) | rm;
            rm = new_rm;
        }
        res
    }

    pub fn push_front_this(&mut self, mut c: u8) {
        debug_assert!(self.size < MAX_N);
        if is_nucl(c) {
            c = dignucl(c);
        }
        self.size += 1;

        let data_size = self.data_size();
        let mut rm = T::from_nucl(c);
        for word in &mut self.data[..data_size] {
            let new_rm = (*word >> (Self::T_BITS - 2)) & T::THREE;
            *word = (*word << 2) | rm;
            rm = new_rm;
        }
    }

    pub fn shift_right(&self, mut c: u8) -> Self {
        if is_nucl(c) {
            c = dignucl(c);
        }
        #[cfg(feature = "expensive-checks")]
        debug_assert!(is_dignucl(c));

        let mut res = *self;
        let data_size = self.data_size();
        let mut rm = T::from_nucl(c);
        for word in &mut res.data[..data_size] {
            let new_rm = (*word >> (Self::T_BITS - 2)) & T::THREE;
            *word = (*word << 2) | rm;
            rm = new_rm;
        }
        if data_size != 0 {
            let mask = T::from_mask(Self::mask_for_last_bucket(self.size) as u128);
            res.data[data_size - 1] = res.data[data_size - 1] & mask;
        }
        res
    }

    pub fn shift_right_this(&mut self, mut c: u8) {
        if is_nucl(c) {
            c = dignucl(c);
        }
        #[cfg(feature = "expensive-checks")]
        debug_assert!(is_dignucl(c));

        let data_size = self.data_size();
        let mut rm = T::from_nucl(c);
        for word in &mut self.data[..data_size] {
            let new_rm = (*word >> (Self::T_BITS - 2)) & T::THREE;
            *word = (*word << 2) | rm;
            rm = new_rm;
        }
        if data_size != 0 {
            let mask = T::from_mask(Self::mask_for_last_bucket(self.size) as u128);
            self.data[data_size - 1] = self.data[data_size - 1] & mask;
        }
    }

    pub fn str(&self) -> String {
        let mut res = String::with_capacity(self.size);
        for i in 0..self.size {
            res.push(char::from(nucl(self.get(i))));
        }
        res
    }

    pub fn err(&self) -> String {
        String::new()
    }

    pub fn full_str(&self) -> String {
        let mut res = String::with_capacity(MAX_N);
        for i in 0..MAX_N {
            res.push(char::from(nucl(self.get(i))));
        }
        res
    }

    pub const fn size(&self) -> usize {
        self.size
    }

    pub const fn data_size(&self) -> usize {
        Self::get_data_size(self.size)
    }

    pub fn data(&self) -> &[T; WORDS] {
        &self.data
    }

    pub fn get_seq<const OUT_N: usize, const OUT_WORDS: usize, OutT: SeqWord>(
        &self,
    ) -> Seq<OUT_N, OUT_WORDS, OutT> {
        debug_assert!(OUT_N == self.size);
        Seq::from_data(&self.copy_as_words::<OUT_WORDS, OutT>())
    }

    pub fn get_sseq<const OUT_N: usize, const OUT_WORDS: usize, OutT: SeqWord>(
        &self,
    ) -> SimpleSeq<OUT_N, OUT_WORDS, OutT> {
        debug_assert!(OUT_N <= MAX_N);
        SimpleSeq::from_data(&self.copy_as_words::<OUT_WORDS, OutT>())
    }

    fn copy_as_words<const OUT_WORDS: usize, OutT: SeqWord>(&self) -> [OutT; OUT_WORDS] {
        let mut result = [OutT::ZERO; OUT_WORDS];
        let src = cast_slice::<T, u8>(&self.data);
        let dst = cast_slice_mut::<OutT, u8>(&mut result);
        dst.copy_from_slice(&src[..dst.len()]);
        result
    }

    pub fn copy_data(&self, dst: &mut [u8]) {
        let src = cast_slice::<T, u8>(&self.data[..self.data_size()]);
        dst[..src.len()].copy_from_slice(src);
    }

    pub fn last(&self) -> u8 {
        self.get(self.size - 1)
    }

    pub fn first(&self) -> u8 {
        self.get(0)
    }

    pub fn get_hash_data(data: &[T], seed: u64) -> usize {
        xxh3_64_with_seed(cast_slice(data), seed) as usize
    }

    pub fn get_hash(&self, seed: u64) -> usize {
        Self::get_hash_data(&self.data[..self.data_size()], seed)
    }

    /// Matches C++ `operator<(const RuntimeSeq&, const RuntimeSeq&)`.
    pub fn less(&self, other: &Self) -> bool {
        for i in 0..self.size {
            if self.get(i) != other.get(i) {
                return self.get(i) < other.get(i);
            }
        }
        self.size < other.size
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Default for RuntimeSeq<MAX_N, WORDS, T> {
    fn default() -> Self {
        Self::new(0)
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> SequenceSource
    for RuntimeSeq<MAX_N, WORDS, T>
{
    fn len(&self) -> usize {
        self.size()
    }

    fn get(&self, index: usize) -> u8 {
        RuntimeSeq::get(self, index)
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Not for RuntimeSeq<MAX_N, WORDS, T> {
    type Output = Self;

    fn not(self) -> Self::Output {
        self.fast_rc()
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Shl<u8> for RuntimeSeq<MAX_N, WORDS, T> {
    type Output = Self;

    fn shl(self, c: u8) -> Self::Output {
        self.shift_left(c)
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> ShlAssign<u8>
    for RuntimeSeq<MAX_N, WORDS, T>
{
    fn shl_assign(&mut self, c: u8) {
        self.shift_left_this(c);
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Shr<u8> for RuntimeSeq<MAX_N, WORDS, T> {
    type Output = Self;

    fn shr(self, c: u8) -> Self::Output {
        self.shift_right(c)
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> ShrAssign<u8>
    for RuntimeSeq<MAX_N, WORDS, T>
{
    fn shr_assign(&mut self, c: u8) {
        self.shift_right_this(c);
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> PartialEq for RuntimeSeq<MAX_N, WORDS, T> {
    fn eq(&self, other: &Self) -> bool {
        // Upstream requires equal lengths. Rust equality also handles
        // different lengths symmetrically for keys in a hash collection.
        let data_size = self.data_size();
        self.size == other.size && self.data[..data_size] == other.data[..data_size]
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Eq for RuntimeSeq<MAX_N, WORDS, T> {}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> Hash for RuntimeSeq<MAX_N, WORDS, T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_usize(self.get_hash(0));
    }
}

impl<const MAX_N: usize, const WORDS: usize, T: SeqWord> fmt::Display
    for RuntimeSeq<MAX_N, WORDS, T>
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.str())
    }
}

/// Matches C++ `RuntimeSeq::hash`.
pub struct RuntimeSeqHash;

impl RuntimeSeqHash {
    pub fn hash<const MAX_N: usize, const WORDS: usize, T: SeqWord>(
        seq: &RuntimeSeq<MAX_N, WORDS, T>,
        seed: u64,
    ) -> usize {
        seq.get_hash(seed)
    }

    pub fn hash_data<const MAX_N: usize, const WORDS: usize, T: SeqWord>(
        data: &[T],
        seed: u64,
    ) -> usize {
        RuntimeSeq::<MAX_N, WORDS, T>::get_hash_data(data, seed)
    }
}

/// Matches C++ `RuntimeSeq::less2`.
pub struct RuntimeSeqLess2;

impl RuntimeSeqLess2 {
    pub fn less<const MAX_N: usize, const WORDS: usize, T: SeqWord>(
        l: &RuntimeSeq<MAX_N, WORDS, T>,
        r: &RuntimeSeq<MAX_N, WORDS, T>,
    ) -> i32 {
        for i in 0..l.size() {
            if l.get(i) != r.get(i) {
                return i32::from(l.get(i) < r.get(i));
            }
        }
        i32::from(l.size() < r.size())
    }
}

/// Matches C++ `RuntimeSeq::less2_fast`.
pub struct RuntimeSeqLess2Fast;

impl RuntimeSeqLess2Fast {
    pub fn less<const MAX_N: usize, const WORDS: usize, T: SeqWord>(
        l: &RuntimeSeq<MAX_N, WORDS, T>,
        r: &RuntimeSeq<MAX_N, WORDS, T>,
    ) -> bool {
        let data_size = l.data_size();
        cast_slice::<T, u8>(&l.data[..data_size]) < cast_slice::<T, u8>(&r.data[..data_size])
    }
}

/// Matches C++ `RuntimeSeq::less3`.
pub struct RuntimeSeqLess3;

impl RuntimeSeqLess3 {
    pub fn less<const MAX_N: usize, const WORDS: usize, T: SeqWord + Ord>(
        l: &RuntimeSeq<MAX_N, WORDS, T>,
        r: &RuntimeSeq<MAX_N, WORDS, T>,
    ) -> bool {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(l.size() == r.size());
        let l_data = l.data();
        let r_data = r.data();
        for i in 0..l.data_size() {
            if l_data[i] != r_data[i] {
                return l_data[i] < r_data[i];
            }
        }
        false
    }
}

pub type RtSeq = RuntimeSeq<UPPER_BOUND, MAX_TS>;
