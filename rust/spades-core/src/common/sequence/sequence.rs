// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::cmp::Ordering;
use std::ffi::CStr;
use std::fmt;
use std::io::{Read, Write};
use std::ops::{Add, Not};
use std::sync::Arc;

use bytemuck::{cast_slice, cast_slice_mut};

use super::nucl::{complement, dignucl, is_dignucl, is_nucl, nucl, nucl2};
use super::rtseq::{RtSeq, RuntimeSeq};
use super::seq::{Seq, SeqWord, SequenceSource};
use super::seq_common::SeqElementType;
use crate::common::math::log::log;

const ST_BITS: usize = size_of::<SeqElementType>() << 3;
const ST_N: usize = ST_BITS >> 1;
const ST_N_BITS: usize = log(ST_N, 2);

const SHORT_SIZE: usize = 2;
const METADATA_OFFSET: usize = (size_of::<SeqElementType>() - 1) * 8;
const DATA_MASK: SeqElementType = (1 << METADATA_OFFSET) - 1;
const RTL_OFFSET: usize = 1;
const RTL_MASK: u8 = 0x1;
const SIZE_OFFSET: usize = 2;
const SIZE_MASK: u8 = 0x3F;
const SHORT_N: usize = (SHORT_SIZE * size_of::<SeqElementType>() - 1) * 4;

const LONG_RTL: u32 = 1 << 31;
const LONG_FROM_MASK: u32 = LONG_RTL - 1;

#[derive(Clone)]
struct LongRep {
    size: u32,
    from_rtl: u32,
    data: Arc<[SeqElementType]>,
}

impl LongRep {
    fn new(size: usize, from: usize, rtl: bool, data: Arc<[SeqElementType]>) -> Self {
        Self {
            size: size as u32,
            from_rtl: (from as u32 & LONG_FROM_MASK) | (u32::from(rtl) * LONG_RTL),
            data,
        }
    }

    fn rtl(&self) -> bool {
        self.from_rtl & LONG_RTL != 0
    }

    fn from(&self) -> usize {
        (self.from_rtl & LONG_FROM_MASK) as usize
    }

    fn size(&self) -> usize {
        self.size as usize
    }
}

#[derive(Clone, Copy)]
struct ShortRep {
    data: [SeqElementType; SHORT_SIZE],
}

impl ShortRep {
    fn metadata(&self) -> u8 {
        (self.data[SHORT_SIZE - 1] >> METADATA_OFFSET) as u8
    }

    fn set_metadata(&mut self, size: usize, rtl: bool) {
        let metadata =
            ((size as u8 & SIZE_MASK) << SIZE_OFFSET) | (u8::from(rtl) << RTL_OFFSET) | 1;
        self.set_metadata_byte(metadata);
    }

    fn set_metadata_byte(&mut self, metadata: u8) {
        self.data[SHORT_SIZE - 1] = (self.data[SHORT_SIZE - 1] & DATA_MASK)
            | (SeqElementType::from(metadata) << METADATA_OFFSET);
    }

    fn rtl(&self) -> bool {
        (self.metadata() >> RTL_OFFSET) & RTL_MASK != 0
    }

    fn size(&self) -> usize {
        ((self.metadata() >> SIZE_OFFSET) & SIZE_MASK) as usize
    }
}

#[derive(Clone)]
enum Rep {
    Short(ShortRep),
    Long(LongRep),
}

/// A packed nucleotide sequence. Longer sequences can share their backing words
/// with substrings and reverse-complement views.
#[derive(Clone)]
pub struct Sequence {
    rep: Rep,
}

impl Sequence {
    const fn is_short_rep(size: usize) -> bool {
        size <= SHORT_N
    }

    const fn data_size_for(size: usize) -> usize {
        (size + ST_N - 1) >> ST_N_BITS
    }

    fn data_size(&self) -> usize {
        Self::data_size_for(self.size())
    }

    fn data_mut(&mut self) -> &mut [SeqElementType] {
        match &mut self.rep {
            Rep::Short(rep) => &mut rep.data,
            Rep::Long(rep) => Arc::get_mut(&mut rep.data).expect("buffer is uniquely owned"),
        }
    }

    fn from(&self) -> usize {
        match &self.rep {
            Rep::Short(_) => 0,
            Rep::Long(rep) => rep.from(),
        }
    }

    fn rtl(&self) -> bool {
        match &self.rep {
            Rep::Short(rep) => rep.rtl(),
            Rep::Long(rep) => rep.rtl(),
        }
    }

    fn init_from_nucls(&mut self, s: &(impl SequenceSource + ?Sized), size: usize, rc: bool) {
        let word_size = Self::data_size_for(size);
        let words = self.data_mut();
        if size == 0 {
            return;
        }

        debug_assert!(is_dignucl(s.get(0)) || is_nucl(s.get(0)));
        let digit_str = is_dignucl(s.get(0));
        let mut data = 0;
        let mut cnt = 0;
        let mut cur = 0;

        if rc {
            for i in (0..size).rev() {
                let c = s.get(i);
                let c = complement(if digit_str { c } else { dignucl(c) });
                data |= (c as i8 as SeqElementType) << cnt;
                cnt += 2;

                if cnt == ST_BITS {
                    words[cur] = data;
                    cur += 1;
                    cnt = 0;
                    data = 0;
                }
            }
        } else {
            for i in 0..size {
                let c = s.get(i);
                let c = if digit_str { c } else { dignucl(c) };
                data |= (c as i8 as SeqElementType) << cnt;
                cnt += 2;

                if cnt == ST_BITS {
                    words[cur] = data;
                    cur += 1;
                    cnt = 0;
                    data = 0;
                }
            }
        }

        if cnt != 0 {
            words[cur] = data;
            cur += 1;
        }
        words[cur..word_size].fill(0);
    }

    fn metadata(&self) -> u8 {
        match &self.rep {
            Rep::Short(rep) => rep.metadata(),
            Rep::Long(_) => 0,
        }
    }

    fn set_metadata(&mut self, val: u8) {
        if let Rep::Short(rep) = &mut self.rep {
            rep.set_metadata_byte(val);
        }
    }

    fn from_size(size: usize) -> Self {
        let rep = if Self::is_short_rep(size) {
            let mut short = ShortRep {
                data: [0; SHORT_SIZE],
            };
            short.set_metadata(size, false);
            Rep::Short(short)
        } else {
            Rep::Long(LongRep::new(
                size,
                0,
                false,
                std::iter::repeat_n(0, Self::data_size_for(size)).collect(),
            ))
        };
        Self { rep }
    }

    fn from_view(seq: &Self, from: usize, size: usize, rtl: bool) -> Self {
        let rep = match &seq.rep {
            Rep::Long(long) => Rep::Long(LongRep::new(size, from, rtl, Arc::clone(&long.data))),
            Rep::Short(short) if from != 0 => {
                let dest_words = Self::data_size_for(seq.size());
                let mut dest = short.data;
                if dest_words == SHORT_SIZE {
                    dest[SHORT_SIZE - 1] &= DATA_MASK;
                }
                Rep::Long(LongRep::new(
                    size,
                    from,
                    rtl,
                    Arc::from(&dest[..dest_words]),
                ))
            }
            Rep::Short(short) => {
                let mut short = *short;
                short.set_metadata(size, rtl);
                Rep::Short(short)
            }
        };
        Self { rep }
    }

    pub fn from_c_str(s: &CStr, rc: bool) -> Self {
        let mut result = Self::from_size(s.to_bytes().len());
        let metadata = result.metadata();
        result.init_from_nucls(s, result.size(), rc);
        if metadata != 0 {
            result.set_metadata(metadata);
        }
        result
    }

    /// Matches C++ `Sequence(char*, bool)`.
    pub fn from_c_str_mut(s: &mut CStr, rc: bool) -> Self {
        Self::from_c_str(s, rc)
    }

    pub fn from_sequence(s: &(impl SequenceSource + ?Sized), rc: bool) -> Self {
        let mut result = Self::from_size(s.len());
        let metadata = result.metadata();
        result.init_from_nucls(s, result.size(), rc);
        if metadata != 0 {
            result.set_metadata(metadata);
        }
        result
    }

    pub fn from_seq<const N: usize, const WORDS: usize>(kmer: &Seq<N, WORDS>, _tag: usize) -> Self {
        let mut result = Self::from_size(Seq::<N, WORDS>::size());
        let metadata = result.metadata();
        kmer.copy_data(cast_slice_mut(result.data_mut()));
        if metadata != 0 {
            result.set_metadata(metadata);
        }
        result
    }

    pub fn from_runtime_seq<const MAX_N: usize, const WORDS: usize>(
        kmer: &RuntimeSeq<MAX_N, WORDS>,
        _tag: usize,
    ) -> Self {
        let mut result = Self::from_size(kmer.size());
        let metadata = result.metadata();
        kmer.copy_data(cast_slice_mut(result.data_mut()));
        if metadata != 0 {
            result.set_metadata(metadata);
        }
        result
    }

    pub fn is_short(&self) -> bool {
        matches!(&self.rep, Rep::Short(_))
    }

    pub fn reverse_complement(&self) -> Self {
        Self::from_view(self, self.from(), self.size(), !self.rtl())
    }

    pub fn get(&self, index: usize) -> u8 {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(index < self.size());
        let words = self.data();
        if self.rtl() {
            let i = self.from() + self.size() - 1 - index;
            let digit = (words[i >> ST_N_BITS] >> ((i & (ST_N - 1)) << 1)) & 3;
            complement(digit as u8)
        } else {
            let i = self.from() + index;
            ((words[i >> ST_N_BITS] >> ((i & (ST_N - 1)) << 1)) & 3) as u8
        }
    }

    /// The backing packed words before applying the view's offset and orientation.
    pub fn data(&self) -> &[SeqElementType] {
        match &self.rep {
            Rep::Short(rep) => &rep.data,
            Rep::Long(rep) => &rep.data,
        }
    }

    pub fn start<const OUT_N: usize, const OUT_WORDS: usize>(&self) -> Seq<OUT_N, OUT_WORDS> {
        Seq::from_sequence(self, 0, OUT_N, false)
    }

    pub fn end<const OUT_N: usize, const OUT_WORDS: usize>(&self) -> Seq<OUT_N, OUT_WORDS> {
        Seq::from_sequence(self, self.size() - OUT_N, OUT_N, false)
    }

    pub fn start_runtime<const MAX_N: usize, const WORDS: usize, T: SeqWord>(
        &self,
        k: usize,
    ) -> RuntimeSeq<MAX_N, WORDS, T> {
        RuntimeSeq::from_sequence(k, self, 0)
    }

    pub fn end_runtime<const MAX_N: usize, const WORDS: usize, T: SeqWord>(
        &self,
        k: usize,
    ) -> RuntimeSeq<MAX_N, WORDS, T> {
        RuntimeSeq::from_sequence(k, self, self.size() - k)
    }

    /// A view over the half-open interval `[from, to)`.
    pub fn subseq(&self, from: usize, to: usize) -> Self {
        debug_assert!(to >= from);
        debug_assert!(to <= self.size());
        if self.rtl() {
            Self::from_view(self, self.from() + self.size() - to, to - from, true)
        } else {
            Self::from_view(self, self.from() + from, to - from, false)
        }
    }

    pub fn subseq_from(&self, from: usize) -> Self {
        self.subseq(from, self.size())
    }

    pub fn first(&self, count: usize) -> Self {
        self.subseq(0, count)
    }

    pub fn last(&self, count: usize) -> Self {
        self.subseq_from(self.size() - count)
    }

    /// Returns `usize::MAX` when the needle is absent, matching the upstream sentinel.
    pub fn find(&self, needle: &Self, from: usize) -> usize {
        let Some(last) = self.size().checked_sub(needle.size()) else {
            return usize::MAX;
        };
        for i in from..=last {
            if self.subseq(i, i + needle.size()) == *needle {
                return i;
            }
        }
        usize::MAX
    }

    pub fn str(&self) -> String {
        let mut res = String::with_capacity(self.size());
        self.append_ascii_to(&mut res);
        res
    }

    pub(crate) fn append_ascii_to(&self, out: &mut String) {
        for i in 0..self.size() {
            out.push(char::from(nucl2(self.get(i))));
        }
    }

    pub fn err(&self) -> String {
        let representation = if self.is_short() { "short" } else { "long" };
        format!(
            "{{ {representation} seq *data={:p}, from_={}, size_={}, rtl_={} }}",
            self.data().as_ptr(),
            self.from(),
            self.size(),
            i32::from(self.rtl())
        )
    }

    pub fn size(&self) -> usize {
        match &self.rep {
            Rep::Short(rep) => rep.size(),
            Rep::Long(rep) => rep.size(),
        }
    }

    pub fn empty(&self) -> bool {
        self.size() == 0
    }

    pub fn contains(&self, s: &(impl SequenceSource + ?Sized), offset: usize) -> bool {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(offset + s.len() <= self.size());

        for i in 0..s.len() {
            if self.get(offset + i) != s.get(i) {
                return false;
            }
        }
        true
    }

    pub(crate) fn contains_packed(&self, kmer: &RtSeq, offset: usize) -> bool {
        self.contains_packed_in_orientation(kmer, offset, false)
    }

    pub(crate) fn contains_packed_in_orientation(
        &self,
        kmer: &RtSeq,
        offset: usize,
        reverse_complement: bool,
    ) -> bool {
        let length = kmer.size();
        let size = self.size();
        if offset > size || length > size - offset {
            return false;
        }

        let reverse = self.rtl() ^ reverse_complement;
        let from = self.from();
        let words = self.data();
        for (i, start) in (0..length).step_by(ST_N).enumerate() {
            let bases = (length - start).min(ST_N);
            let position = if reverse {
                from + size - offset - start - bases
            } else {
                from + offset + start
            };
            let word = position / ST_N;
            let shift = 2 * (position % ST_N);
            let bits = 2 * bases;
            let mask = SeqElementType::MAX >> (ST_BITS - bits);
            let mut observed = words[word] >> shift;
            if shift + bits > ST_BITS {
                observed |= words[word + 1] << (ST_BITS - shift);
            }
            if reverse {
                // Reverse the order of the two-bit bases, then complement them.
                const LOW_BITS: SeqElementType = SeqElementType::MAX / 3;
                let reversed = observed.reverse_bits();
                let paired = ((reversed & LOW_BITS) << 1) | ((reversed >> 1) & LOW_BITS);
                observed = !paired >> (ST_BITS - bits);
            }
            if (observed ^ kmer.data()[i]) & mask != 0 {
                return false;
            }
        }
        true
    }

    pub fn raw_compare(s1: &Self, s2: &Self) -> bool {
        #[cfg(feature = "expensive-checks")]
        {
            debug_assert!(s1.from() == 0);
            debug_assert!(s2.from() == 0);
            debug_assert!(!s1.rtl());
            debug_assert!(!s2.rtl());
        }

        if s1.size() != s2.size() {
            return s1.size() < s2.size();
        }

        let d1 = s1.data();
        let d2 = s2.data();
        for i in 0..s1.data_size() {
            if d1[i] != d2[i] {
                return d1[i] < d2[i];
            }
        }
        false
    }

    fn read_header(&mut self, file: &mut impl Read) -> bool {
        let mut bytes = [0; size_of::<usize>()];
        if file.read_exact(&mut bytes).is_err() {
            return false;
        }
        let size = usize::from_ne_bytes(bytes);
        if u32::try_from(size).is_err() {
            return false;
        }
        *self = Self::from_size(size);
        true
    }

    fn write_header(&self, file: &mut impl Write) -> bool {
        debug_assert!(self.from() == 0);
        debug_assert!(!self.rtl());
        file.write_all(&self.size().to_ne_bytes()).is_ok()
    }

    pub fn bin_read(&mut self, file: &mut impl Read) -> bool {
        let mut result = Self::default();
        if !result.read_header(file) {
            return false;
        }

        let metadata = result.metadata();
        let data_size = result.data_size();
        if file
            .read_exact(cast_slice_mut(&mut result.data_mut()[..data_size]))
            .is_err()
        {
            return false;
        }
        if metadata != 0 {
            result.set_metadata(metadata);
        }
        *self = result;
        true
    }

    pub fn bin_write(&self, file: &mut impl Write) -> bool {
        if self.from() != 0 || self.rtl() {
            return Self::from_sequence(self, false).bin_write(file);
        }

        self.write_header(file)
            && file
                .write_all(cast_slice(&self.data()[..self.data_size()]))
                .is_ok()
    }
}

impl Default for Sequence {
    fn default() -> Self {
        Self::from_size(0)
    }
}

impl SequenceSource for Sequence {
    fn len(&self) -> usize {
        self.size()
    }

    fn get(&self, index: usize) -> u8 {
        Sequence::get(self, index)
    }
}

impl Not for Sequence {
    type Output = Self;

    fn not(self) -> Self::Output {
        self.reverse_complement()
    }
}

impl PartialEq for Sequence {
    fn eq(&self, other: &Self) -> bool {
        if self.size() != other.size() {
            return false;
        }
        if let (Rep::Long(a), Rep::Long(b)) = (&self.rep, &other.rep) {
            if Arc::ptr_eq(&a.data, &b.data) && a.from_rtl == b.from_rtl {
                return true;
            }
        }
        for i in 0..self.size() {
            if self.get(i) != other.get(i) {
                return false;
            }
        }
        true
    }
}

impl Eq for Sequence {}

impl PartialOrd for Sequence {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Sequence {
    fn cmp(&self, other: &Self) -> Ordering {
        for i in 0..self.size().min(other.size()) {
            let order = self.get(i).cmp(&other.get(i));
            if order != Ordering::Equal {
                return order;
            }
        }
        self.size().cmp(&other.size())
    }
}

impl Add for &Sequence {
    type Output = Sequence;

    fn add(self, rhs: Self) -> Self::Output {
        let mut seq = self.str();
        seq.push_str(&rhs.str());
        Sequence::from_sequence(seq.as_bytes(), false)
    }
}

impl fmt::Display for Sequence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.str())
    }
}

#[derive(Default)]
pub struct SequenceBuilder {
    buf: Vec<u8>,
}

impl SequenceBuilder {
    pub fn append(&mut self, s: &(impl SequenceSource + ?Sized)) -> &mut Self {
        for i in 0..s.len() {
            self.buf.push(s.get(i));
        }
        self
    }

    pub fn append_nucl(&mut self, c: u8) -> &mut Self {
        self.buf.push(c);
        self
    }

    pub fn build_sequence(&self) -> Sequence {
        Sequence::from_sequence(self.buf.as_slice(), false)
    }

    pub fn size(&self) -> usize {
        self.buf.len()
    }

    pub fn clear(&mut self) {
        self.buf.clear();
    }

    pub fn get(&self, index: usize) -> u8 {
        #[cfg(feature = "expensive-checks")]
        debug_assert!(index < self.buf.len());
        self.buf[index]
    }

    pub fn str(&self) -> String {
        let mut s = String::with_capacity(self.buf.len());
        for &c in &self.buf {
            s.push(char::from(nucl(c)));
        }
        s
    }
}
