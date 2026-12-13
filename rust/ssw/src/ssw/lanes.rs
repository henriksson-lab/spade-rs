// Copyright (c) 2012-1015 Boston College.
// See LICENSE for details.

// SSE2 is a baseline feature of x86-64.
#[cfg(target_arch = "x86_64")]
mod implementation {
    use std::arch::x86_64::*;

    #[derive(Clone, Copy)]
    pub(crate) struct Byte(__m128i);
    #[derive(Clone, Copy)]
    pub(crate) struct Word(__m128i);

    impl Byte {
        pub fn from_array(a: [u8; 16]) -> Self {
            // SAFETY: Both types have the same size and all bits are valid.
            Self(unsafe { std::mem::transmute::<[u8; 16], __m128i>(a) })
        }
        pub fn to_array(self) -> [u8; 16] {
            // SAFETY: Both types have the same size and all bits are valid.
            unsafe { std::mem::transmute::<__m128i, [u8; 16]>(self.0) }
        }
        #[inline]
        pub fn splat(value: u8) -> Self {
            Self(unsafe { _mm_set1_epi8(value as i8) })
        }
        #[inline]
        pub fn add(self, rhs: Self) -> Self {
            Self(unsafe { _mm_adds_epu8(self.0, rhs.0) })
        }
        #[inline]
        pub fn sub(self, rhs: Self) -> Self {
            Self(unsafe { _mm_subs_epu8(self.0, rhs.0) })
        }
        #[inline]
        pub fn max(self, rhs: Self) -> Self {
            Self(unsafe { _mm_max_epu8(self.0, rhs.0) })
        }
        #[inline]
        pub fn shift_lane(self) -> Self {
            Self(unsafe { _mm_slli_si128::<1>(self.0) })
        }
        #[inline]
        pub fn any_gt(self, rhs: Self) -> bool {
            unsafe {
                _mm_movemask_epi8(_mm_cmpeq_epi8(
                    _mm_subs_epu8(self.0, rhs.0),
                    _mm_setzero_si128(),
                )) != 0xffff
            }
        }
        #[inline]
        pub fn horizontal_max(self) -> u8 {
            unsafe {
                let v = _mm_max_epu8(self.0, _mm_srli_si128::<8>(self.0));
                let v = _mm_max_epu8(v, _mm_srli_si128::<4>(v));
                let v = _mm_max_epu8(v, _mm_srli_si128::<2>(v));
                let v = _mm_max_epu8(v, _mm_srli_si128::<1>(v));
                _mm_extract_epi16::<0>(v) as u8
            }
        }
    }

    impl Word {
        pub fn from_array(a: [i16; 8]) -> Self {
            // SAFETY: Both types have the same size and all bits are valid.
            Self(unsafe { std::mem::transmute::<[i16; 8], __m128i>(a) })
        }
        pub fn to_array(self) -> [i16; 8] {
            // SAFETY: Both types have the same size and all bits are valid.
            unsafe { std::mem::transmute::<__m128i, [i16; 8]>(self.0) }
        }
        #[inline]
        pub fn splat(value: i16) -> Self {
            Self(unsafe { _mm_set1_epi16(value) })
        }
        #[inline]
        pub fn add(self, rhs: Self) -> Self {
            Self(unsafe { _mm_adds_epi16(self.0, rhs.0) })
        }
        #[inline]
        pub fn sub(self, rhs: Self) -> Self {
            Self(unsafe { _mm_subs_epu16(self.0, rhs.0) })
        }
        #[inline]
        pub fn max(self, rhs: Self) -> Self {
            Self(unsafe { _mm_max_epi16(self.0, rhs.0) })
        }
        #[inline]
        pub fn shift_lane(self) -> Self {
            Self(unsafe { _mm_slli_si128::<2>(self.0) })
        }
        #[inline]
        pub fn any_gt(self, rhs: Self) -> bool {
            unsafe { _mm_movemask_epi8(_mm_cmpgt_epi16(self.0, rhs.0)) != 0 }
        }
        #[inline]
        pub fn horizontal_max(self) -> i16 {
            unsafe {
                let v = _mm_max_epi16(self.0, _mm_srli_si128::<8>(self.0));
                let v = _mm_max_epi16(v, _mm_srli_si128::<4>(v));
                let v = _mm_max_epi16(v, _mm_srli_si128::<2>(v));
                _mm_extract_epi16::<0>(v) as i16
            }
        }
    }
}

// NEON is a baseline feature of the aarch64 targets supported by SPAdes.
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
mod implementation {
    use std::arch::aarch64::*;

    #[derive(Clone, Copy)]
    pub(crate) struct Byte(uint8x16_t);
    #[derive(Clone, Copy)]
    pub(crate) struct Word(int16x8_t);

    impl Byte {
        pub fn from_array(a: [u8; 16]) -> Self {
            Self(unsafe { std::mem::transmute::<[u8; 16], uint8x16_t>(a) })
        }
        pub fn to_array(self) -> [u8; 16] {
            unsafe { std::mem::transmute::<uint8x16_t, [u8; 16]>(self.0) }
        }
        #[inline]
        pub fn splat(value: u8) -> Self {
            Self(unsafe { vdupq_n_u8(value) })
        }
        #[inline]
        pub fn add(self, rhs: Self) -> Self {
            Self(unsafe { vqaddq_u8(self.0, rhs.0) })
        }
        #[inline]
        pub fn sub(self, rhs: Self) -> Self {
            Self(unsafe { vqsubq_u8(self.0, rhs.0) })
        }
        #[inline]
        pub fn max(self, rhs: Self) -> Self {
            Self(unsafe { vmaxq_u8(self.0, rhs.0) })
        }
        #[inline]
        pub fn shift_lane(self) -> Self {
            Self(unsafe { vextq_u8::<15>(vdupq_n_u8(0), self.0) })
        }
        #[inline]
        pub fn any_gt(self, rhs: Self) -> bool {
            unsafe { vmaxvq_u8(vcgtq_u8(self.0, rhs.0)) != 0 }
        }
        #[inline]
        pub fn horizontal_max(self) -> u8 {
            unsafe { vmaxvq_u8(self.0) }
        }
    }

    impl Word {
        pub fn from_array(a: [i16; 8]) -> Self {
            Self(unsafe { std::mem::transmute::<[i16; 8], int16x8_t>(a) })
        }
        pub fn to_array(self) -> [i16; 8] {
            unsafe { std::mem::transmute::<int16x8_t, [i16; 8]>(self.0) }
        }
        #[inline]
        pub fn splat(value: i16) -> Self {
            Self(unsafe { vdupq_n_s16(value) })
        }
        #[inline]
        pub fn add(self, rhs: Self) -> Self {
            Self(unsafe { vqaddq_s16(self.0, rhs.0) })
        }
        #[inline]
        pub fn sub(self, rhs: Self) -> Self {
            unsafe {
                Self(vreinterpretq_s16_u16(vqsubq_u16(
                    vreinterpretq_u16_s16(self.0),
                    vreinterpretq_u16_s16(rhs.0),
                )))
            }
        }
        #[inline]
        pub fn max(self, rhs: Self) -> Self {
            Self(unsafe { vmaxq_s16(self.0, rhs.0) })
        }
        #[inline]
        pub fn shift_lane(self) -> Self {
            Self(unsafe { vextq_s16::<7>(vdupq_n_s16(0), self.0) })
        }
        #[inline]
        pub fn any_gt(self, rhs: Self) -> bool {
            unsafe { vmaxvq_u16(vcgtq_s16(self.0, rhs.0)) != 0 }
        }
        #[inline]
        pub fn horizontal_max(self) -> i16 {
            unsafe { vmaxvq_s16(self.0) }
        }
    }
}

#[cfg(not(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_feature = "neon")
)))]
mod implementation {
    macro_rules! striped_lanes {
        ($name:ident, $lane:ty, $bits:ty, $size:expr) => {
            #[derive(Clone, Copy)]
            pub(crate) struct $name([$lane; $size]);
            impl $name {
                pub fn from_array(a: [$lane; $size]) -> Self {
                    Self(a)
                }
                pub fn to_array(self) -> [$lane; $size] {
                    self.0
                }
                pub fn splat(value: $lane) -> Self {
                    Self([value; $size])
                }
                pub fn add(self, rhs: Self) -> Self {
                    Self(std::array::from_fn(|i| self.0[i].saturating_add(rhs.0[i])))
                }
                pub fn sub(self, rhs: Self) -> Self {
                    Self(std::array::from_fn(|i| {
                        (self.0[i] as $bits).saturating_sub(rhs.0[i] as $bits) as $lane
                    }))
                }
                pub fn max(self, rhs: Self) -> Self {
                    Self(std::array::from_fn(|i| self.0[i].max(rhs.0[i])))
                }
                pub fn shift_lane(self) -> Self {
                    let mut out = [0; $size];
                    out[1..].copy_from_slice(&self.0[..$size - 1]);
                    Self(out)
                }
                pub fn any_gt(self, rhs: Self) -> bool {
                    self.0.into_iter().zip(rhs.0).any(|(a, b)| a > b)
                }
                pub fn horizontal_max(self) -> $lane {
                    self.0.into_iter().fold(0, <$lane>::max)
                }
            }
        };
    }
    striped_lanes!(Byte, u8, u8, 16);
    striped_lanes!(Word, i16, u16, 8);
}

pub(super) use implementation::{Byte, Word};
