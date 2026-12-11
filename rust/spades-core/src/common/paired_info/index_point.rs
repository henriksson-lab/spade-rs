// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::fmt;
use std::io::{self, Read, Write};
use std::ops::{Add, AddAssign, MulAssign, Neg};

use crate::common::io::binary::{NativeValue, Serializer};
use crate::common::math::xmath::{eq, ls, round_to_zero};

macro_rules! float_newtype {
    ($name:ident) => {
        #[repr(transparent)]
        #[derive(Clone, Copy, Debug, Default, PartialEq, PartialOrd)]
        pub struct $name(pub f32);

        impl $name {
            pub const MIN: Self = Self(f32::MIN);
            pub const MAX: Self = Self(f32::MAX);
        }

        impl From<f32> for $name {
            fn from(value: f32) -> Self {
                Self(value)
            }
        }

        impl From<f64> for $name {
            fn from(value: f64) -> Self {
                Self(value as f32)
            }
        }

        impl From<$name> for f32 {
            fn from(value: $name) -> Self {
                value.0
            }
        }

        impl From<$name> for f64 {
            fn from(value: $name) -> Self {
                f64::from(value.0)
            }
        }

        impl AddAssign<f64> for $name {
            fn add_assign(&mut self, value: f64) {
                self.0 += value as f32;
            }
        }

        impl MulAssign<f64> for $name {
            fn mul_assign(&mut self, value: f64) {
                self.0 *= value as f32;
            }
        }

        impl Neg for $name {
            type Output = Self;

            fn neg(self) -> Self {
                Self(-self.0)
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                self.0.fmt(formatter)
            }
        }
    };
}

float_newtype!(DeDistance);
float_newtype!(DeWeight);

impl From<i32> for DeDistance {
    fn from(value: i32) -> Self {
        Self(value as f32)
    }
}

impl From<usize> for DeDistance {
    fn from(value: usize) -> Self {
        Self(value as f32)
    }
}

pub type DeVariance = f32;
pub type DeGap = f32;
pub type DeCropWeight = f32;

pub trait SaturatingWord: Copy {
    const MAX: u64;

    fn from_u64(value: u64) -> Self;
    fn into_u64(self) -> u64;
}

macro_rules! saturating_words {
    ($($word:ty),+) => {$(
        impl SaturatingWord for $word {
            const MAX: u64 = <$word>::MAX as u64;

            fn from_u64(value: u64) -> Self {
                value as Self
            }

            fn into_u64(self) -> u64 {
                self as u64
            }
        }
    )+};
}

saturating_words!(u8, u16, u32, u64, usize);

/// A small unsigned integer with saturated arithmetic and a shifted zero.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeSat<T, const OFFSET: u64 = 0>(T);

impl<T: SaturatingWord, const OFFSET: u64> DeSat<T, OFFSET> {
    pub fn new(value: i32) -> Self {
        let shifted = (i128::from(value) + i128::from(OFFSET)).clamp(0, i128::from(T::MAX));
        Self(T::from_u64(shifted as u64))
    }

    pub fn max() -> Self {
        Self(T::from_u64(T::MAX))
    }
}

impl<T: SaturatingWord, const OFFSET: u64> From<f32> for DeSat<T, OFFSET> {
    fn from(value: f32) -> Self {
        Self::new(value as i32)
    }
}

impl<T: SaturatingWord, const OFFSET: u64> From<DeSat<T, OFFSET>> for f32 {
    fn from(value: DeSat<T, OFFSET>) -> Self {
        value.0.into_u64() as f32 - OFFSET as f32
    }
}

impl<T: SaturatingWord, const OFFSET: u64> Default for DeSat<T, OFFSET> {
    fn default() -> Self {
        Self::new(0)
    }
}

impl<T: SaturatingWord, const OFFSET: u64> AddAssign for DeSat<T, OFFSET> {
    fn add_assign(&mut self, rhs: Self) {
        let sum = self.0.into_u64().saturating_add(rhs.0.into_u64());
        self.0 = T::from_u64(sum.min(T::MAX).saturating_sub(OFFSET));
    }
}

pub trait PointScalar: Copy + Default + From<f32> + Into<f32> {}
impl<T: Copy + Default + From<f32> + Into<f32>> PointScalar for T {}

pub trait IndexPoint: Copy + Default + PartialEq + Serializer {
    /// Merging an equivalent point keeps the existing distance exactly.
    const MERGE_PRESERVES_DISTANCE: bool = false;

    fn distance(self) -> f32;
    fn weight(self) -> f32;
    fn variance(self) -> f32;
    fn with_distance(self, distance: f32) -> Self;
    fn merged(self, other: Self) -> Self;
}

fn cmp_distance(left: f32, right: f32) -> Ordering {
    if ls(left, right) {
        Ordering::Less
    } else if ls(right, left) {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

#[repr(C, align(8))]
#[derive(Clone, Copy, Debug, Default)]
pub struct RawPointT<D, W> {
    pub d: D,
    pub weight: W,
}

impl<D, W> RawPointT<D, W> {
    pub fn new(d: impl Into<D>, weight: impl Into<W>) -> Self {
        Self {
            d: d.into(),
            weight: weight.into(),
        }
    }

    pub const fn variance(&self) -> DeVariance {
        0.0
    }
}

impl<D: PointScalar, W: PointScalar> AddAssign for RawPointT<D, W> {
    fn add_assign(&mut self, rhs: Self) {
        self.weight = W::from(self.weight.into() + rhs.weight.into());
    }
}

impl<D: PointScalar, W: PointScalar> Add for RawPointT<D, W> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self::new(self.d, W::from(rhs.weight.into() + self.weight.into()))
    }
}

impl<D: PointScalar, W: PointScalar> Neg for RawPointT<D, W> {
    type Output = Self;

    fn neg(self) -> Self {
        Self::new(D::from(-self.d.into()), self.weight)
    }
}

impl<D: PointScalar, W: PointScalar> PartialEq for RawPointT<D, W> {
    fn eq(&self, rhs: &Self) -> bool {
        eq(self.d.into(), rhs.d.into())
    }
}

impl<D: PointScalar, W: PointScalar> PartialOrd for RawPointT<D, W> {
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        Some(cmp_distance(self.d.into(), rhs.d.into()))
    }
}

impl<D: PointScalar, W: PointScalar> fmt::Display for RawPointT<D, W> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "Point:  distance = {}, weight = {}",
            self.distance(),
            self.weight()
        )
    }
}

impl<D: PointScalar, W: PointScalar> Serializer for RawPointT<D, W> {
    fn write<B: Write + ?Sized>(&self, stream: &mut B) -> io::Result<()> {
        self.distance().write_raw(stream)?;
        self.weight().write_raw(stream)
    }

    fn read<B: Read + ?Sized>(stream: &mut B) -> io::Result<Self> {
        let distance = f32::read_raw(stream)?;
        let weight = f32::read_raw(stream)?;
        Ok(Self::new(D::from(distance), W::from(weight)))
    }
}

impl<D: PointScalar, W: PointScalar> IndexPoint for RawPointT<D, W> {
    const MERGE_PRESERVES_DISTANCE: bool = true;

    fn distance(self) -> f32 {
        self.d.into()
    }

    fn weight(self) -> f32 {
        self.weight.into()
    }

    fn variance(self) -> f32 {
        0.0
    }

    fn with_distance(self, distance: f32) -> Self {
        Self::new(D::from(distance), self.weight)
    }

    fn merged(self, other: Self) -> Self {
        self + other
    }
}

pub type RawPoint = RawPointT<DeDistance, DeWeight>;
pub type RawGapPoint = RawPointT<DeGap, DeCropWeight>;

pub fn rounded_d<P: IndexPoint>(point: &P) -> i32 {
    round_to_zero(point.distance())
}

#[repr(C, align(8))]
#[derive(Clone, Copy, Debug, Default)]
pub struct PointT<D, W> {
    pub d: D,
    pub weight: W,
    pub var: DeVariance,
}

impl<D, W> PointT<D, W> {
    pub fn new(d: impl Into<D>, weight: impl Into<W>, var: DeVariance) -> Self {
        Self {
            d: d.into(),
            weight: weight.into(),
            var,
        }
    }

    pub const fn variance(&self) -> DeVariance {
        self.var
    }
}

impl<D, W> From<RawPointT<D, W>> for PointT<D, W> {
    fn from(point: RawPointT<D, W>) -> Self {
        Self::new(point.d, point.weight, 0.0)
    }
}

impl<D: PointScalar, W: PointScalar> PointT<D, W> {
    pub fn lt(&self, other: &Self) -> bool {
        ls(self.weight.into(), other.weight.into())
    }
}

impl<D: PointScalar, W: PointScalar> PartialEq for PointT<D, W> {
    fn eq(&self, rhs: &Self) -> bool {
        eq(self.d.into(), rhs.d.into())
    }
}

impl<D: PointScalar, W: PointScalar> PartialOrd for PointT<D, W> {
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        Some(cmp_distance(self.d.into(), rhs.d.into()))
    }
}

impl<D: PointScalar, W: PointScalar> Add for PointT<D, W> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        let (left, right) = (self.distance(), rhs.distance());
        let left_bound = (left - self.var).min(right - rhs.var);
        let right_bound = (left + self.var).max(right + rhs.var);
        Self::new(
            D::from((left_bound + right_bound) * 0.5),
            W::from(self.weight() + rhs.weight()),
            (right_bound - left_bound) * 0.5,
        )
    }
}

impl<D: PointScalar, W: PointScalar> Neg for PointT<D, W> {
    type Output = RawPointT<D, W>;

    fn neg(self) -> Self::Output {
        RawPointT::<D, W>::new(D::from(-self.distance()), self.weight)
    }
}

impl<D: PointScalar, W: PointScalar> fmt::Display for PointT<D, W> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        RawPointT::<D, W>::new(self.d, self.weight).fmt(formatter)
    }
}

impl<D: PointScalar, W: PointScalar> Serializer for PointT<D, W> {
    fn write<B: Write + ?Sized>(&self, stream: &mut B) -> io::Result<()> {
        // PointT inherits the raw point codec, which serializes its 8-byte base.
        RawPointT::<D, W>::new(self.d, self.weight).write(stream)
    }

    fn read<B: Read + ?Sized>(stream: &mut B) -> io::Result<Self> {
        RawPointT::read(stream).map(Self::from)
    }

    fn read_into<B: Read + ?Sized>(&mut self, stream: &mut B) -> io::Result<()> {
        let point = RawPointT::<D, W>::read(stream)?;
        self.d = point.d;
        self.weight = point.weight;
        Ok(())
    }
}

impl<D: PointScalar, W: PointScalar> IndexPoint for PointT<D, W> {
    fn distance(self) -> f32 {
        self.d.into()
    }

    fn weight(self) -> f32 {
        self.weight.into()
    }

    fn variance(self) -> f32 {
        self.var
    }

    fn with_distance(self, distance: f32) -> Self {
        Self::new(D::from(distance), self.weight, self.var)
    }

    fn merged(self, other: Self) -> Self {
        self + other
    }
}

pub type Point = PointT<DeDistance, DeWeight>;
pub type GapPoint = PointT<DeGap, DeCropWeight>;

pub trait IndexPointTraits {
    type Gapped: IndexPoint;
    type Expanded: IndexPoint;

    fn shrink(point: Self::Expanded, edge: DeDistance) -> Self::Gapped;
    fn expand(point: Self::Gapped, edge: DeDistance) -> Self::Expanded;
}

#[derive(Clone, Copy, Debug, Default)]
pub struct RawPointTraits;

impl IndexPointTraits for RawPointTraits {
    type Gapped = RawGapPoint;
    type Expanded = RawPoint;

    fn shrink(point: Self::Expanded, edge: DeDistance) -> Self::Gapped {
        RawGapPoint::new(point.distance() - f32::from(edge), point.weight())
    }

    fn expand(point: Self::Gapped, edge: DeDistance) -> Self::Expanded {
        RawPoint::new(point.distance() + f32::from(edge), point.weight())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PointTraits;

impl IndexPointTraits for PointTraits {
    type Gapped = GapPoint;
    type Expanded = Point;

    fn shrink(point: Point, edge: DeDistance) -> GapPoint {
        GapPoint::new(
            point.distance() - f32::from(edge),
            point.weight(),
            point.var,
        )
    }

    fn expand(point: GapPoint, edge: DeDistance) -> Point {
        Point::new(
            point.distance() + f32::from(edge),
            point.weight(),
            point.var,
        )
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, PartialOrd)]
pub struct PairInfo<E> {
    pub first: E,
    pub second: E,
    pub point: Point,
}

impl<E> PairInfo<E> {
    pub fn new(first: E, second: E, point: Point) -> Self {
        Self {
            first,
            second,
            point,
        }
    }

    pub fn from_distance(
        first: E,
        second: E,
        distance: DeDistance,
        weight: DeWeight,
        var: DeDistance,
    ) -> Self {
        Self::new(first, second, Point::new(distance, weight, f32::from(var)))
    }

    pub fn d(&self) -> f64 {
        self.point.d.into()
    }

    pub fn weight(&self) -> f64 {
        self.point.weight.into()
    }

    pub fn var(&self) -> f64 {
        self.point.var.into()
    }

    pub fn rounded_d(&self) -> i32 {
        round_to_zero(self.d())
    }
}

impl<E: fmt::Display> fmt::Display for PairInfo<E> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "PairInfo: first = {}, second = {}Point : {}",
            self.first, self.second, self.point
        )
    }
}

pub fn backward_info<E: Copy>(info: &PairInfo<E>) -> PairInfo<E> {
    PairInfo::new(info.second, info.first, (-info.point).into())
}
