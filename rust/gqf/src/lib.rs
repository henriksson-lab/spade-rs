// Port of the GQF implementation vendored by SPAdes. See LICENSE and SOURCE.md.

mod archive;
mod counter;
mod cursor;
mod operations;
mod removal;
mod slots;

use std::io;

pub use cursor::{Entry, Iter, Qfi};
pub use slots::shift_into_b2;

const SLOTS_PER_BLOCK: usize = 64;
const REGION_SLOTS: u64 = 4096;
const BLOCK_HEADER: usize = 17;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Metadata {
    pub size: u64,
    pub seed: u32,
    pub nslots: u64,
    pub xnslots: u64,
    pub key_bits: u64,
    pub value_bits: u64,
    pub key_remainder_bits: u64,
    pub bits_per_slot: u64,
    pub range: u64,
    pub nblocks: u64,
    pub nelts: u64,
    pub ndistinct_elts: u64,
    pub noccupied_slots: u64,
    pub num_locks: u64,
}

impl Metadata {
    fn new(nslots: u64, key_bits: u32, value_bits: u32, seed: u32) -> io::Result<Self> {
        if !nslots.is_power_of_two() {
            return Err(invalid_geometry());
        }
        let key_remainder_bits = key_bits
            .checked_sub(nslots.trailing_zeros())
            .ok_or_else(invalid_geometry)?;
        let bits_per_slot = key_remainder_bits
            .checked_add(value_bits)
            .filter(|bits| (2..=56).contains(bits))
            .ok_or_else(invalid_geometry)?;
        if bits_per_slot + nslots.trailing_zeros() >= 64 {
            return Err(invalid_geometry());
        }
        let xnslots = (nslots as f64 + 10.0 * (nslots as f64).sqrt()) as u64;
        let nblocks = xnslots.div_ceil(SLOTS_PER_BLOCK as u64);
        let size = nblocks
            .checked_mul((BLOCK_HEADER + 8 * bits_per_slot as usize) as u64)
            .and_then(|bytes| usize::try_from(bytes).ok())
            .filter(|&bytes| bytes <= isize::MAX as usize)
            .ok_or_else(invalid_geometry)? as u64;
        Ok(Self {
            size,
            seed,
            nslots,
            xnslots,
            key_bits: key_bits.into(),
            value_bits: value_bits.into(),
            key_remainder_bits: key_remainder_bits.into(),
            bits_per_slot: bits_per_slot.into(),
            range: nslots << bits_per_slot,
            nblocks,
            nelts: 0,
            ndistinct_elts: 0,
            noccupied_slots: 0,
            num_locks: xnslots / REGION_SLOTS + 2,
        })
    }

    fn width(&self) -> usize {
        self.bits_per_slot as usize
    }
}

fn invalid_geometry() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "unsupported quotient filter geometry",
    )
}

enum Blocks {
    Owned(Vec<u8>),
    Mapped(memmap2::MmapMut),
}

/// Counting quotient filter with the packed GQF block layout.
///
/// Mutating operations borrow the filter exclusively. Use an external lock
/// when sharing mutable state between threads.
pub struct QuotientFilter {
    metadata: Metadata,
    blocks: Blocks,
}

impl QuotientFilter {
    pub fn new(slots: u64, key_bits: u32, value_bits: u32, seed: u32) -> io::Result<Self> {
        let metadata = Metadata::new(slots, key_bits, value_bits, seed)?;
        let mut blocks = Vec::new();
        blocks
            .try_reserve_exact(metadata.size as usize)
            .map_err(io::Error::other)?;
        blocks.resize(metadata.size as usize, 0);
        Ok(Self {
            metadata,
            blocks: Blocks::Owned(blocks),
        })
    }

    pub fn metadata(&self) -> &Metadata {
        &self.metadata
    }

    pub fn reset(&mut self) {
        self.metadata.nelts = 0;
        self.metadata.ndistinct_elts = 0;
        self.metadata.noccupied_slots = 0;
        self.blocks_mut().fill(0);
        self.update_mapped_metadata();
    }

    /// Safe independent copy of the metadata and block bytes.
    pub fn copy(&self) -> Self {
        Self {
            metadata: self.metadata,
            blocks: Blocks::Owned(self.blocks().to_vec()),
        }
    }

    fn full(&self) -> bool {
        self.metadata.noccupied_slots >= self.metadata.nslots - self.metadata.nslots / 20
    }
}

#[inline]
fn bitmask(bits: usize) -> u64 {
    u64::MAX.checked_shr((64 - bits) as u32).unwrap_or(0)
}
