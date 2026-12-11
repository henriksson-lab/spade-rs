// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;
use std::io::{self, Read, Write};
use std::ops::{BitAnd, BitAndAssign, BitOr, BitOrAssign};
use std::sync::atomic::{AtomicU8, Ordering::Relaxed};

use crate::common::io::binary::Serializer;
use crate::common::kmer_index::ph_map::storing_traits::Conjugate;

pub const fn invert_byte_slow(mut a: u8) -> u8 {
    let mut res = 0;
    let mut i = 0;
    while i < 8 {
        res <<= 1;
        res += a & 1;
        a >>= 1;
        i += 1;
    }
    res
}

pub const fn count_invert_byte() -> [u8; 256] {
    let mut result = [0; 256];
    let mut a = 0;
    while a < result.len() {
        result[a] = invert_byte_slow(a as u8);
        a += 1;
    }
    result
}

pub const fn invert_byte(a: u8) -> u8 {
    const PRECALC: [u8; 256] = count_invert_byte();
    PRECALC[a as usize]
}

pub fn memor(lhs: &mut [u8], rhs: &[u8], count: usize) {
    for (lhs, rhs) in lhs[..count].iter_mut().zip(&rhs[..count]) {
        *lhs |= *rhs;
    }
}

pub fn memand(lhs: &mut [u8], rhs: &[u8], count: usize) {
    for (lhs, rhs) in lhs[..count].iter_mut().zip(&rhs[..count]) {
        *lhs &= *rhs;
    }
}

#[repr(transparent)]
#[derive(Default)]
pub struct InOutMask {
    mask: AtomicU8,
}

impl InOutMask {
    const fn check_unique(mask: u8) -> bool {
        const UNIQUE: [bool; 16] = [
            false, true, true, false, true, false, false, false, true, false, false, false, false,
            false, false, false,
        ];
        UNIQUE[mask as usize]
    }

    /// Returns 8 for a mask without a unique continuation.
    const fn get_unique(mask: u8) -> u8 {
        const NEXT: [u8; 16] = [8, 0, 1, 8, 2, 8, 8, 8, 3, 8, 8, 8, 8, 8, 8, 8];
        NEXT[mask as usize]
    }

    const fn count(mask: u8) -> usize {
        const COUNT: [usize; 16] = [0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4];
        COUNT[mask as usize]
    }

    const fn inv_position(nucl: u8, as_is: bool) -> u8 {
        if as_is { nucl } else { 7 - nucl }
    }

    fn outgoing(&self) -> u8 {
        self.get_mask() & 0xF
    }

    fn incoming(&self) -> u8 {
        (self.get_mask() >> 4) & 0xF
    }

    pub const fn new(mask: u8) -> Self {
        Self {
            mask: AtomicU8::new(mask),
        }
    }

    pub fn get_mask(&self) -> u8 {
        self.mask.load(Relaxed)
    }

    pub fn conjugate<K: ?Sized>(&self, _key: &K) -> Self {
        Self::new(invert_byte(self.get_mask()))
    }

    pub fn add_outgoing(&self, nnucl: u8, as_is: bool) {
        let nmask = 1 << Self::inv_position(nnucl, as_is);
        if self.get_mask() & nmask == 0 {
            self.mask.fetch_or(nmask, Relaxed);
        }
    }

    pub fn add_incoming(&self, pnucl: u8, as_is: bool) {
        let pmask = 1 << Self::inv_position(pnucl + 4, as_is);
        if self.get_mask() & pmask == 0 {
            self.mask.fetch_or(pmask, Relaxed);
        }
    }

    pub fn delete_outgoing(&self, nnucl: u8, as_is: bool) {
        let nmask = 1 << Self::inv_position(nnucl, as_is);
        if self.get_mask() & nmask != 0 {
            self.mask.fetch_and(!nmask, Relaxed);
        }
    }

    pub fn delete_incoming(&self, pnucl: u8, as_is: bool) {
        let pmask = 1 << Self::inv_position(pnucl + 4, as_is);
        if self.get_mask() & pmask != 0 {
            self.mask.fetch_and(!pmask, Relaxed);
        }
    }

    pub fn isolate_vertex(&self) {
        self.mask.store(0, Relaxed);
    }

    pub fn check_outgoing(&self, nucl: u8) -> bool {
        u32::from(self.get_mask()) & (1 << nucl) != 0
    }

    pub fn check_incoming(&self, nucl: u8) -> bool {
        u32::from(self.get_mask()) & (1 << (4 + nucl)) != 0
    }

    pub fn is_dead_end(&self) -> bool {
        self.outgoing() == 0
    }

    pub fn is_dead_start(&self) -> bool {
        self.incoming() == 0
    }

    pub fn is_junction(&self) -> bool {
        !self.check_unique_outgoing() || !self.check_unique_incoming()
    }

    pub fn check_unique_outgoing(&self) -> bool {
        Self::check_unique(self.outgoing())
    }

    pub fn check_unique_incoming(&self) -> bool {
        Self::check_unique(self.incoming())
    }

    pub fn get_unique_outgoing(&self) -> u8 {
        Self::get_unique(self.outgoing())
    }

    pub fn get_unique_incoming(&self) -> u8 {
        Self::get_unique(self.incoming())
    }

    pub fn outgoing_edge_count(&self) -> usize {
        Self::count(self.outgoing())
    }

    pub fn incoming_edge_count(&self) -> usize {
        Self::count(self.incoming())
    }
}

impl Clone for InOutMask {
    fn clone(&self) -> Self {
        Self::new(self.get_mask())
    }
}

impl<K: ?Sized> Conjugate<K> for InOutMask {
    fn conjugate(&self, key: &K) -> Self {
        InOutMask::conjugate(self, key)
    }
}

impl BitOrAssign for InOutMask {
    fn bitor_assign(&mut self, rhs: Self) {
        *self.mask.get_mut() |= rhs.get_mask();
    }
}

impl BitAndAssign for InOutMask {
    fn bitand_assign(&mut self, rhs: Self) {
        *self.mask.get_mut() &= rhs.get_mask();
    }
}

impl BitOr for InOutMask {
    type Output = Self;

    fn bitor(mut self, rhs: Self) -> Self::Output {
        self |= rhs;
        self
    }
}

impl BitAnd for InOutMask {
    type Output = Self;

    fn bitand(mut self, rhs: Self) -> Self::Output {
        self &= rhs;
        self
    }
}

impl fmt::Display for InOutMask {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:08b}", self.get_mask())
    }
}

impl Serializer for InOutMask {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.get_mask().write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        u8::read(stream).map(Self::new)
    }
}
