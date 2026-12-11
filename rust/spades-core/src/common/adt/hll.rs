// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};
use std::marker::PhantomData;
use std::ops::{Deref, DerefMut};

use crate::common::io::binary::access::BinArchive;
use crate::common::io::binary::{Serializer, StreamArchiveReader, StreamArchiveWriter};

pub type Digest = u64;

#[derive(Clone)]
pub struct Hll<const PRECISION: u32 = 24> {
    data: Vec<u8>,
}

impl<const PRECISION: u32> Hll<PRECISION> {
    const M: usize = 1 << PRECISION;
    const MASK: u64 = ((Self::M as u64) - 1) << (64 - PRECISION);

    const fn alpha(precision: u32) -> f64 {
        match precision {
            7.. => 0.7213 / (1.0 + 1.079 / (1_u64 << precision) as f64),
            6 => 0.709,
            5 => 0.697,
            _ => 0.673,
        }
    }

    pub fn new() -> Self {
        assert!(PRECISION > 0 && PRECISION < usize::BITS);
        Self {
            data: vec![0; Self::M],
        }
    }

    pub fn add(&mut self, digest: Digest) {
        let id = ((digest & Self::MASK) >> (64 - PRECISION)) as usize;
        let rho = ((digest & !Self::MASK).leading_zeros() - PRECISION + 1) as u8;
        if self.data[id] < rho {
            self.data[id] = rho;
        }
    }

    pub fn merge(&mut self, other: &Self) {
        assert_eq!(self.data.len(), other.data.len());
        for (bucket, other_bucket) in self.data.iter_mut().zip(&other.data) {
            *bucket = (*bucket).max(*other_bucket);
        }
    }

    pub fn cardinality(&self) -> f64 {
        let m = Self::M as f64;
        let mut res = Self::alpha(PRECISION) * m * m;
        let sum = self
            .data
            .iter()
            .fold(0.0, |sum, &bucket| sum + (-f64::from(bucket)).exp2());
        let zeros_bucket_count = self.data.iter().filter(|&&bucket| bucket == 0).count();
        res /= sum;
        if res <= 5.0 * m / 2.0 && zeros_bucket_count > 0 {
            m * (m.ln() - (zeros_bucket_count as f64).ln())
        } else {
            res
        }
    }

    pub fn upper_bound_cardinality(&self) -> f64 {
        1.1 * self.cardinality()
    }

    pub fn clear(&mut self) {
        self.data.fill(0);
    }

    fn read_registers<R: Read + ?Sized>(
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<Vec<u8>> {
        let count: usize = archive.get()?;
        if count != Self::M {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "HLL register count does not match the sketch precision",
            ));
        }
        let mut registers = vec![0; count];
        archive.stream().read_exact(&mut registers)?;
        Ok(registers)
    }
}

impl<const PRECISION: u32> Default for Hll<PRECISION> {
    fn default() -> Self {
        Self::new()
    }
}

impl<const PRECISION: u32> BinArchive for Hll<PRECISION> {
    fn bin_archive_write<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        archive.write(&self.data.len())?;
        archive.stream().write_all(&self.data)
    }

    fn bin_archive_read<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        self.data = Self::read_registers(archive)?;
        Ok(())
    }
}

impl<const PRECISION: u32> Serializer for Hll<PRECISION> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.bin_archive_write(&mut StreamArchiveWriter::new(stream))
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            data: Self::read_registers(&mut StreamArchiveReader::new(stream))?,
        })
    }
}

#[derive(Clone)]
pub struct HllWithHasher<T, const PRECISION: u32 = 24, H = fn(&T) -> Digest> {
    inner: Hll<PRECISION>,
    hasher: Option<H>,
    item: PhantomData<fn(&T)>,
}

impl<T, const PRECISION: u32, H> HllWithHasher<T, PRECISION, H> {
    pub fn new(hasher: H) -> Self {
        Self {
            inner: Hll::new(),
            hasher: Some(hasher),
            item: PhantomData,
        }
    }

    pub fn add(&mut self, value: &T)
    where
        H: Fn(&T) -> Digest,
    {
        let digest = self.hasher.as_ref().expect("HLL hasher is missing")(value);
        self.inner.add(digest);
    }

    pub fn add_digest(&mut self, digest: Digest) {
        self.inner.add(digest);
    }
}

impl<T, const PRECISION: u32, H> Default for HllWithHasher<T, PRECISION, H> {
    fn default() -> Self {
        Self {
            inner: Hll::new(),
            hasher: None,
            item: PhantomData,
        }
    }
}

impl<T, const PRECISION: u32, H> Deref for HllWithHasher<T, PRECISION, H> {
    type Target = Hll<PRECISION>;

    fn deref(&self) -> &Self::Target {
        &self.inner
    }
}

impl<T, const PRECISION: u32, H> DerefMut for HllWithHasher<T, PRECISION, H> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.inner
    }
}

impl<T, const PRECISION: u32, H> BinArchive for HllWithHasher<T, PRECISION, H> {
    fn bin_archive_write<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        self.inner.bin_archive_write(archive)
    }

    fn bin_archive_read<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        self.inner.bin_archive_read(archive)
    }
}

impl<T, const PRECISION: u32, H> Serializer for HllWithHasher<T, PRECISION, H> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.inner.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            inner: Hll::read(stream)?,
            hasher: None,
            item: PhantomData,
        })
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.inner.read_into(stream)
    }
}
