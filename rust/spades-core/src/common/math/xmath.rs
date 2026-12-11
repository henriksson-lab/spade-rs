//***************************************************************************
//* Copyright (c) 2023-2024 SPAdes team
//* Copyright (c) 2015-2022 Saint Petersburg State University
//* Copyright (c) 2011-2014 Saint Petersburg Academic University
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

// Copyright 2005, Google Inc.
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
// notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
// copyright notice, this list of conditions and the following disclaimer
// in the documentation and/or other materials provided with the
// distribution.
//     * Neither the name of Google Inc. nor the names of its
// contributors may be used to endorse or promote products derived from
// this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// Authors: wan@google.com (Zhanyong Wan), eefacm@gmail.com (Sean Mcafee)
//
// The Google C++ Testing Framework (Google Test)

use std::ops::Add;

/// IEEE floating-point operations used by the SPAdes comparison helpers.
pub trait IeeeFloat: Copy + PartialOrd + Add<Output = Self> {
    const BIT_COUNT: u32;
    const FRACTION_BIT_COUNT: u32;
    const EPS: Self;
    const ZERO: Self;
    const HALF: Self;

    fn to_bits(self) -> u64;
    fn from_bits(bits: u64) -> Self;
    fn abs(self) -> Self;
    fn floor(self) -> Self;
    fn to_i32(self) -> i32;
}

macro_rules! impl_ieee_float {
    ($float:ty, $bits:ty, $eps:expr) => {
        impl IeeeFloat for $float {
            const BIT_COUNT: u32 = <$bits>::BITS;
            const FRACTION_BIT_COUNT: u32 = <$float>::MANTISSA_DIGITS - 1;
            const EPS: Self = $eps;
            const ZERO: Self = 0.0;
            const HALF: Self = 0.5;

            fn to_bits(self) -> u64 {
                u64::from(<$float>::to_bits(self))
            }

            fn from_bits(bits: u64) -> Self {
                <$float>::from_bits(bits as $bits)
            }

            fn abs(self) -> Self {
                <$float>::abs(self)
            }

            fn floor(self) -> Self {
                <$float>::floor(self)
            }

            fn to_i32(self) -> i32 {
                self as i32
            }
        }
    };
}

impl_ieee_float!(f32, u32, 1e-5);
impl_ieee_float!(f64, u64, 1e-10);

/// View of an IEEE value for comparing distances in units of least precision.
#[derive(Clone, Copy, Debug)]
pub struct FloatingPoint<T>(T);

impl<T: IeeeFloat> FloatingPoint<T> {
    pub const BIT_COUNT: u32 = T::BIT_COUNT;
    pub const FRACTION_BIT_COUNT: u32 = T::FRACTION_BIT_COUNT;
    pub const EXPONENT_BIT_COUNT: u32 = Self::BIT_COUNT - 1 - Self::FRACTION_BIT_COUNT;
    pub const SIGN_BIT_MASK: u64 = 1 << (Self::BIT_COUNT - 1);
    pub const FRACTION_BIT_MASK: u64 = (1 << Self::FRACTION_BIT_COUNT) - 1;
    pub const EXPONENT_BIT_MASK: u64 =
        ((1 << Self::EXPONENT_BIT_COUNT) - 1) << Self::FRACTION_BIT_COUNT;
    pub const MAX_ULPS: u64 = 4;

    pub fn new(value: T) -> Self {
        Self(value)
    }

    pub fn reinterpret_bits(bits: u64) -> T {
        T::from_bits(bits)
    }

    pub fn infinity() -> T {
        Self::reinterpret_bits(Self::EXPONENT_BIT_MASK)
    }

    pub fn bits(&self) -> u64 {
        self.0.to_bits()
    }

    pub fn exponent_bits(&self) -> u64 {
        Self::EXPONENT_BIT_MASK & self.bits()
    }

    pub fn fraction_bits(&self) -> u64 {
        Self::FRACTION_BIT_MASK & self.bits()
    }

    pub fn sign_bit(&self) -> u64 {
        Self::SIGN_BIT_MASK & self.bits()
    }

    pub fn is_nan(&self) -> bool {
        self.exponent_bits() == Self::EXPONENT_BIT_MASK && self.fraction_bits() != 0
    }

    pub fn almost_equals(&self, rhs: &Self) -> bool {
        if self.is_nan() || rhs.is_nan() {
            return false;
        }
        Self::distance_between_sign_and_magnitude_numbers(self.bits(), rhs.bits()) <= Self::MAX_ULPS
    }

    fn sign_and_magnitude_to_biased(sam: u64) -> u64 {
        if Self::SIGN_BIT_MASK & sam != 0 {
            sam.wrapping_neg() & (u64::MAX >> (64 - Self::BIT_COUNT))
        } else {
            Self::SIGN_BIT_MASK | sam
        }
    }

    fn distance_between_sign_and_magnitude_numbers(sam1: u64, sam2: u64) -> u64 {
        let biased1 = Self::sign_and_magnitude_to_biased(sam1);
        let biased2 = Self::sign_and_magnitude_to_biased(sam2);
        biased1.abs_diff(biased2)
    }
}

pub fn eps<T: IeeeFloat>() -> T {
    T::EPS
}

pub fn eq<T: IeeeFloat>(lhs: T, rhs: T) -> bool {
    let lhs = FloatingPoint::new(lhs);
    let rhs = FloatingPoint::new(rhs);
    lhs.almost_equals(&rhs)
}

pub fn ls<T: IeeeFloat>(lhs: T, rhs: T) -> bool {
    !eq(lhs, rhs) && lhs < rhs
}

pub fn gr<T: IeeeFloat>(lhs: T, rhs: T) -> bool {
    ls(rhs, lhs)
}

pub fn le<T: IeeeFloat>(lhs: T, rhs: T) -> bool {
    !ls(rhs, lhs)
}

pub fn ge<T: IeeeFloat>(lhs: T, rhs: T) -> bool {
    !ls(lhs, rhs)
}

pub fn floor<T: IeeeFloat>(value: T) -> T {
    (value + eps::<T>()).floor()
}

pub fn round<T: IeeeFloat>(value: T) -> T {
    floor(value + T::HALF)
}

pub fn round_to_zero<T: IeeeFloat>(value: T) -> i32 {
    let mut result = round(value.abs()).to_i32();
    if ls(value, T::ZERO) {
        result = -result;
    }
    result
}

pub fn in_bounds<T: IeeeFloat>(min_value: T, middle_value: T, max_value: T) -> bool {
    ls(min_value, middle_value) && ls(middle_value, max_value)
}

pub fn update_value_if_needed<T: IeeeFloat>(variable: &mut T, new_value: T) -> bool {
    let changed = !eq(*variable, new_value);
    if changed {
        *variable = new_value;
    }
    changed
}
