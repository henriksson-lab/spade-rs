// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::fmt;
use std::io::{self, Read, Write};
use std::mem::size_of;
use std::ops::Range;
use std::slice;

use crate::common::adt::flat_set::{FlatSet, KeyCompare};
use crate::common::adt::small_pod_vector::SmallPodVector;
use crate::common::io::binary::access::BinArchiveSaveLoad;
use crate::common::io::binary::{Serializer, StreamArchiveReader, StreamArchiveWriter};
use crate::common::math::xmath::ls;

use super::index_point::{GapPoint, IndexPoint, Point, RawGapPoint, RawPoint};

#[derive(Clone, Copy, Debug, Default)]
struct DistanceOrder;

impl<P: IndexPoint> KeyCompare<P> for DistanceOrder {
    fn compare(&self, left: &P, right: &P) -> Ordering {
        if ls(left.distance(), right.distance()) {
            Ordering::Less
        } else if ls(right.distance(), left.distance()) {
            Ordering::Greater
        } else {
            Ordering::Equal
        }
    }
}

#[derive(Clone, Debug)]
pub struct Histogram<P: IndexPoint> {
    tree: FlatSet<P, DistanceOrder, SmallPodVector<P>>,
}

impl<P: IndexPoint> Histogram<P> {
    pub const VALUE_SIZE: usize = size_of::<P>();

    pub fn new() -> Self {
        Self {
            tree: FlatSet::new(),
        }
    }

    pub fn from_points(points: impl IntoIterator<Item = P>) -> Self {
        Self {
            tree: FlatSet::from_values(points),
        }
    }

    pub fn as_slice(&self) -> &[P] {
        self.tree.as_slice()
    }

    pub fn iter(&self) -> slice::Iter<'_, P> {
        self.tree.iter()
    }

    pub fn lower_bound(&self, key: &P) -> usize {
        self.tree.lower_bound(key)
    }

    pub fn upper_bound(&self, key: &P) -> usize {
        self.tree.upper_bound(key)
    }

    pub fn equal_range(&self, key: &P) -> Range<usize> {
        self.tree.equal_range(key)
    }

    pub fn clear(&mut self) {
        self.tree.clear();
    }

    pub fn swap(&mut self, other: &mut Self) {
        self.tree.swap(&mut other.tree);
    }

    pub fn size(&self) -> usize {
        self.tree.size()
    }

    pub fn max_size(&self) -> usize {
        self.tree.max_size()
    }

    pub fn empty(&self) -> bool {
        self.tree.empty()
    }

    pub fn bytes_used(&self) -> usize {
        self.tree.bytes_used()
    }

    pub fn find(&self, key: &P) -> Option<&P> {
        self.tree.find(key)
    }

    pub fn count(&self, key: &P) -> usize {
        self.tree.count(key)
    }

    pub fn insert(&mut self, value: P) -> (usize, bool) {
        self.tree.insert(value)
    }

    pub fn insert_with_hint(&mut self, hint: usize, value: P) -> usize {
        self.tree.insert_with_hint(hint, value)
    }

    pub fn insert_range(&mut self, points: impl IntoIterator<Item = P>) {
        self.tree.insert_range(points);
    }

    pub fn erase(&mut self, key: &P) -> usize {
        self.tree.erase(key)
    }

    pub fn erase_index(&mut self, index: usize) -> usize {
        self.tree.erase_index(index)
    }

    pub fn erase_range(&mut self, range: Range<usize>) {
        self.tree.erase_range(range);
    }

    pub fn merge_point(&mut self, point: P) -> usize {
        let (position, inserted) = self.insert(point);
        if inserted {
            return 1;
        }
        if P::MERGE_PRESERVES_DISTANCE {
            let existing = self.tree.iter_mut().nth(position).expect("histogram point");
            let updated = existing.merged(point);
            debug_assert_eq!(existing.distance().to_bits(), updated.distance().to_bits());
            *existing = updated;
        } else {
            let updated = self.as_slice()[position].merged(point);
            let hint = self.erase_index(position);
            self.insert_with_hint(hint, updated);
        }
        0
    }

    pub fn merge(&mut self, other: impl IntoIterator<Item = P>) -> usize {
        if self.empty() {
            self.insert_range(other);
            return self.size();
        }

        let old_size = self.size();
        for point in other {
            self.merge_point(point);
        }
        self.size().wrapping_sub(old_size)
    }
}

impl<P: IndexPoint> Default for Histogram<P> {
    fn default() -> Self {
        Self::new()
    }
}

impl<P: IndexPoint> PartialEq for Histogram<P> {
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<'a, P: IndexPoint> IntoIterator for &'a Histogram<P> {
    type Item = &'a P;
    type IntoIter = slice::Iter<'a, P>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<P: IndexPoint> FromIterator<P> for Histogram<P> {
    fn from_iter<I: IntoIterator<Item = P>>(iter: I) -> Self {
        Self::from_points(iter)
    }
}

impl<P: IndexPoint> BinArchiveSaveLoad for Histogram<P> {
    fn bin_archive_load<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        if !self.empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cannot load into a nonempty histogram",
            ));
        }
        let count = archive.get::<usize>()?;
        let mut points = Self::new();
        for _ in 0..count {
            points.insert(archive.get::<P>()?);
        }
        *self = points;
        Ok(())
    }

    fn bin_archive_save<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        archive.write(&self.size())?;
        for point in self {
            archive.write(point)?;
        }
        Ok(())
    }
}

impl<P: IndexPoint> Serializer for Histogram<P> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.bin_archive_save(&mut StreamArchiveWriter::new(stream))
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut histogram = Self::new();
        histogram.read_into(stream)?;
        Ok(histogram)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_archive_load(&mut StreamArchiveReader::new(stream))
    }
}

impl<P: IndexPoint + fmt::Display> fmt::Display for Histogram<P> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{{")?;
        for point in self {
            write!(formatter, "{point}; ")?;
        }
        write!(formatter, "}}")
    }
}

pub type RawGapHistogram = Histogram<RawGapPoint>;
pub type GapHistogram = Histogram<GapPoint>;
pub type RawHistogram = Histogram<RawPoint>;
pub type HistogramWithWeight = Histogram<Point>;
