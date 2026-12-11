// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};
use std::marker::PhantomData;
use std::ops::{Deref, DerefMut};
use std::sync::atomic::{AtomicU64, Ordering::SeqCst};

use crate::common::io::binary::access::BinArchiveSaveLoad;
use crate::common::io::binary::{Serializer, StreamArchiveReader, StreamArchiveWriter};

use super::lemiere_mod_reduce::multiply_high_u64;

const fn cell_num(value: u64, count: u64) -> u64 {
    multiply_high_u64(value, count)
}

const fn pairhash(x: u64, y: u64, index: u64) -> u64 {
    x.wrapping_add(index.wrapping_mul(y))
        .wrapping_add(index.wrapping_mul(index))
}

fn save_data<W: Write + ?Sized>(
    archive: &mut StreamArchiveWriter<'_, W>,
    num_hashes: usize,
    cells: usize,
    data: &[AtomicU64],
) -> io::Result<()> {
    archive.write(&num_hashes)?;
    archive.write(&cells)?;
    archive.write(&data.len())?;
    for entry in data {
        archive.raw(&entry.load(SeqCst))?;
    }
    Ok(())
}

fn load_data<R: Read + ?Sized>(
    archive: &mut StreamArchiveReader<'_, R>,
    cells_per_entry: usize,
) -> io::Result<(usize, usize, Vec<AtomicU64>)> {
    let num_hashes = archive.get()?;
    let cells: usize = archive.get()?;
    let size: usize = archive.get()?;
    if size != cells.div_ceil(cells_per_entry) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Bloom filter cell count does not match the archive size",
        ));
    }

    let mut data = Vec::new();
    for _ in 0..size {
        let mut entry = 0_u64;
        archive.raw(&mut entry)?;
        data.push(AtomicU64::new(entry));
    }
    Ok((num_hashes, cells, data))
}

pub struct BloomFilter<T, H = fn(&T, u64) -> u64> {
    hasher: Option<H>,
    num_hashes: usize,
    cells: usize,
    data: Vec<AtomicU64>,
    item: PhantomData<fn(&T)>,
}

impl<T, H> BloomFilter<T, H> {
    const CELLS_PER_ENTRY: usize = u64::BITS as usize;

    pub fn new(hasher: H, cells: usize, num_hashes: usize) -> Self {
        Self {
            hasher: Some(hasher),
            num_hashes,
            cells,
            data: (0..cells.div_ceil(Self::CELLS_PER_ENTRY))
                .map(|_| AtomicU64::new(0))
                .collect(),
            item: PhantomData,
        }
    }

    pub fn add(&self, value: &T) -> bool
    where
        H: Fn(&T, u64) -> u64,
    {
        let mut duplicate = true;
        let hasher = self
            .hasher
            .as_ref()
            .expect("Bloom filter hasher is missing");
        let d1 = hasher(value, 0xDEAD);
        let d2 = hasher(value, 0xBEEF);
        for i in 0..self.num_hashes {
            let digest = pairhash(d1, d2, i as u64);
            let cell = cell_num(digest, self.cells as u64) as usize;
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = cell - pos * Self::CELLS_PER_ENTRY;
            let old = self.data[pos].fetch_or(1_u64 << offset, SeqCst);
            duplicate &= ((old >> offset) & 1) != 0;
        }
        !duplicate
    }

    pub fn lookup(&self, value: &T) -> usize
    where
        H: Fn(&T, u64) -> u64,
    {
        let hasher = self
            .hasher
            .as_ref()
            .expect("Bloom filter hasher is missing");
        let d1 = hasher(value, 0xDEAD);
        let d2 = hasher(value, 0xBEEF);
        for i in 0..self.num_hashes {
            let digest = pairhash(d1, d2, i as u64);
            let cell = cell_num(digest, self.cells as u64) as usize;
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = cell - pos * Self::CELLS_PER_ENTRY;
            if ((self.data[pos].load(SeqCst) >> offset) & 1) == 0 {
                return 0;
            }
        }
        1
    }

    pub fn clear(&self) {
        for entry in &self.data {
            entry.store(0, SeqCst);
        }
    }

    pub fn merge(&self, other: &Self) {
        assert_eq!(self.data.len(), other.data.len());
        assert_eq!(self.num_hashes, other.num_hashes);
        assert_eq!(self.cells, other.cells);
        for cell in 0..self.cells {
            let pos = cell / Self::CELLS_PER_ENTRY;
            self.data[pos].fetch_or(other.data[pos].load(SeqCst), SeqCst);
        }
    }
}

impl<T, H> Default for BloomFilter<T, H> {
    fn default() -> Self {
        Self {
            hasher: None,
            num_hashes: 0,
            cells: 0,
            data: Vec::new(),
            item: PhantomData,
        }
    }
}

impl<T, H> BinArchiveSaveLoad for BloomFilter<T, H> {
    fn bin_archive_save<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        save_data(archive, self.num_hashes, self.cells, &self.data)
    }

    fn bin_archive_load<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        (self.num_hashes, self.cells, self.data) = load_data(archive, Self::CELLS_PER_ENTRY)?;
        Ok(())
    }
}

impl<T, H> Serializer for BloomFilter<T, H> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.bin_archive_save(&mut StreamArchiveWriter::new(stream))
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut filter = Self::default();
        filter.read_into(stream)?;
        Ok(filter)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_archive_load(&mut StreamArchiveReader::new(stream))
    }
}

pub struct CascadingBloomFilter<T, const DEPTH: usize, H = fn(&T, u64) -> u64> {
    filters: Vec<BloomFilter<T, H>>,
}

impl<T, const DEPTH: usize, H: Clone + Fn(&T, u64) -> u64> CascadingBloomFilter<T, DEPTH, H> {
    pub fn new(hasher: H, mut cells: usize, num_hashes: usize, damp_factor: f64) -> Self {
        let mut filters = Vec::with_capacity(DEPTH);
        for _ in 0..DEPTH {
            filters.push(BloomFilter::new(hasher.clone(), cells, num_hashes));
            cells = ((cells as f64 * damp_factor) as usize).max(1000);
        }
        Self { filters }
    }

    pub fn add(&self, value: &T) -> usize {
        for (i, filter) in self.filters.iter().enumerate() {
            if filter.lookup(value) != 0 {
                continue;
            }
            if filter.add(value) {
                return i;
            }
        }
        DEPTH
    }

    pub fn lookup(&self, value: &T) -> usize {
        for (i, filter) in self.filters.iter().enumerate() {
            if filter.lookup(value) != 0 {
                continue;
            }
            return i;
        }
        DEPTH
    }
}

pub struct CountingBloomFilter<T, const WIDTH: u32 = 4, H = fn(&T, u64) -> usize> {
    hasher: Option<H>,
    num_hashes: usize,
    cells: usize,
    data: Vec<AtomicU64>,
    item: PhantomData<fn(&T)>,
}

impl<T, const WIDTH: u32, H> CountingBloomFilter<T, WIDTH, H> {
    const CELL_MASK: u64 = (1_u64 << WIDTH) - 1;
    const CELLS_PER_ENTRY: usize = (u64::BITS / WIDTH) as usize;

    pub fn new(hasher: H, cells: usize, num_hashes: usize) -> Self {
        assert!(WIDTH.is_power_of_two() && WIDTH < u64::BITS);
        Self {
            hasher: Some(hasher),
            num_hashes,
            cells,
            data: (0..cells.div_ceil(Self::CELLS_PER_ENTRY))
                .map(|_| AtomicU64::new(0))
                .collect(),
            item: PhantomData,
        }
    }

    pub fn add(&self, value: &T)
    where
        H: Fn(&T, u64) -> usize,
    {
        let hasher = self
            .hasher
            .as_ref()
            .expect("Bloom filter hasher is missing");
        let d1 = hasher(value, 0xDEAD) as u64;
        let d2 = hasher(value, 0xBEEF) as u64;
        for i in 0..self.num_hashes {
            let digest = pairhash(d1, d2, i as u64) as usize;
            let cell = cell_num(digest as u64, self.cells as u64) as usize;
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = (cell - pos * Self::CELLS_PER_ENTRY) as u32 * WIDTH;
            let entry = &self.data[pos];
            let mask = Self::CELL_MASK << offset;
            loop {
                let old = entry.load(SeqCst);
                if old & mask == mask {
                    break;
                }
                let new = old + (1_u64 << offset);
                if entry.compare_exchange(old, new, SeqCst, SeqCst).is_ok() {
                    break;
                }
            }
        }
    }

    pub fn lookup(&self, value: &T) -> usize
    where
        H: Fn(&T, u64) -> usize,
    {
        let mut count = Self::CELL_MASK;
        let hasher = self
            .hasher
            .as_ref()
            .expect("Bloom filter hasher is missing");
        let d1 = hasher(value, 0xDEAD) as u64;
        let d2 = hasher(value, 0xBEEF) as u64;
        for i in 0..self.num_hashes {
            let digest = pairhash(d1, d2, i as u64) as usize;
            let cell = cell_num(digest as u64, self.cells as u64) as usize;
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = (cell - pos * Self::CELLS_PER_ENTRY) as u32 * WIDTH;
            let cell_count = (self.data[pos].load(SeqCst) >> offset) & Self::CELL_MASK;
            count = count.min(cell_count);
            if count == 0 {
                break;
            }
        }
        count as usize
    }

    pub fn clear(&self) {
        for entry in &self.data {
            entry.store(0, SeqCst);
        }
    }

    pub fn load_factor(&self) -> f64 {
        let mut loaded = 0;
        for cell in 0..self.cells {
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = (cell - pos * Self::CELLS_PER_ENTRY) as u32 * WIDTH;
            let mask = Self::CELL_MASK << offset;
            let value = self.data[pos].load(SeqCst) & mask;
            loaded += usize::from(value != 0);
        }
        loaded as f64 / self.cells as f64
    }

    pub fn merge(&mut self, other: &Self) {
        self.try_merge(other).expect("compatible Bloom filters");
    }

    pub fn try_merge(&mut self, other: &Self) -> io::Result<()> {
        if self.cells == 0
            || self.cells != other.cells
            || self.num_hashes != other.num_hashes
            || self.data.len() != other.data.len()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "counting Bloom filter dimensions differ",
            ));
        }
        for cell in 0..self.cells {
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = (cell - pos * Self::CELLS_PER_ENTRY) as u32 * WIDTH;
            let mask = Self::CELL_MASK << offset;
            let entry = &mut self.data[pos];
            let current = *entry.get_mut();
            let value = current & mask;
            let other_value = other.data[pos].load(SeqCst) & mask;
            let mut merged = current.wrapping_add(other_value) & mask;
            if merged < value {
                merged = mask;
            }
            *entry.get_mut() = (current & !mask) | merged;
        }
        Ok(())
    }
}

impl<T, const WIDTH: u32, H> Default for CountingBloomFilter<T, WIDTH, H> {
    fn default() -> Self {
        assert!(WIDTH.is_power_of_two() && WIDTH < u64::BITS);
        Self {
            hasher: None,
            num_hashes: 0,
            cells: 0,
            data: Vec::new(),
            item: PhantomData,
        }
    }
}

impl<T, const WIDTH: u32, H> BinArchiveSaveLoad for CountingBloomFilter<T, WIDTH, H> {
    fn bin_archive_save<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        save_data(archive, self.num_hashes, self.cells, &self.data)
    }

    fn bin_archive_load<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        (self.num_hashes, self.cells, self.data) = load_data(archive, Self::CELLS_PER_ENTRY)?;
        Ok(())
    }
}

impl<T, const WIDTH: u32, H> Serializer for CountingBloomFilter<T, WIDTH, H> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.bin_archive_save(&mut StreamArchiveWriter::new(stream))
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut filter = Self::default();
        filter.read_into(stream)?;
        Ok(filter)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_archive_load(&mut StreamArchiveReader::new(stream))
    }
}

pub struct BitcountingBloomFilter<T, const WIDTH: u32 = 4, H = fn(&T, u64) -> usize> {
    inner: CountingBloomFilter<T, WIDTH, H>,
}

impl<T, const WIDTH: u32, H> BitcountingBloomFilter<T, WIDTH, H> {
    const CELL_MASK: u64 = CountingBloomFilter::<T, WIDTH, H>::CELL_MASK;
    const CELLS_PER_ENTRY: usize = CountingBloomFilter::<T, WIDTH, H>::CELLS_PER_ENTRY;

    pub fn new(hasher: H, cells: usize, num_hashes: usize) -> Self {
        Self {
            inner: CountingBloomFilter::new(hasher, cells, num_hashes),
        }
    }

    pub fn add(&self, value: &T)
    where
        H: Fn(&T, u64) -> usize,
    {
        let hasher = self
            .inner
            .hasher
            .as_ref()
            .expect("Bloom filter hasher is missing");
        let d1 = hasher(value, 0xDEAD) as u64;
        let d2 = hasher(value, 0xBEEF) as u64;
        for i in 0..self.inner.num_hashes {
            let digest = pairhash(d1, d2, i as u64) as usize;
            let cell = cell_num(digest as u64, self.inner.cells as u64) as usize;
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = (cell - pos * Self::CELLS_PER_ENTRY) as u32 * WIDTH;
            let entry = &self.inner.data[pos];
            let mask = Self::CELL_MASK << offset;
            loop {
                let value = entry.load(SeqCst) & mask;
                if value == mask {
                    break;
                }
                let cell_count = value >> offset;
                let next_bit = u64::BITS - cell_count.leading_zeros() + offset;
                if entry.fetch_or(1_u64 << next_bit, SeqCst) & mask == value {
                    break;
                }
            }
        }
    }

    pub fn lookup(&self, value: &T) -> usize
    where
        H: Fn(&T, u64) -> usize,
    {
        let mut count = Self::CELL_MASK as usize;
        let hasher = self
            .inner
            .hasher
            .as_ref()
            .expect("Bloom filter hasher is missing");
        let d1 = hasher(value, 0xDEAD) as u64;
        let d2 = hasher(value, 0xBEEF) as u64;
        for i in 0..self.inner.num_hashes {
            let digest = pairhash(d1, d2, i as u64) as usize;
            let cell = cell_num(digest as u64, self.inner.cells as u64) as usize;
            let pos = cell / Self::CELLS_PER_ENTRY;
            let offset = (cell - pos * Self::CELLS_PER_ENTRY) as u32 * WIDTH;
            let entry = (self.inner.data[pos].load(SeqCst) >> offset) & Self::CELL_MASK;
            let cell_count = (u64::BITS - entry.leading_zeros()) as usize;
            count = count.min(cell_count);
        }
        count
    }

    pub fn merge(&mut self, _other: &Self) {
        unimplemented!("bitcounting Bloom filter merge");
    }
}

impl<T, const WIDTH: u32, H> Deref for BitcountingBloomFilter<T, WIDTH, H> {
    type Target = CountingBloomFilter<T, WIDTH, H>;

    fn deref(&self) -> &Self::Target {
        &self.inner
    }
}

impl<T, const WIDTH: u32, H> DerefMut for BitcountingBloomFilter<T, WIDTH, H> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.inner
    }
}

impl<T, const WIDTH: u32, H> Serializer for BitcountingBloomFilter<T, WIDTH, H> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.inner.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            inner: CountingBloomFilter::read(stream)?,
        })
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.inner.read_into(stream)
    }
}
