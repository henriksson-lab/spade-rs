use std::fs::{File, OpenOptions};
use std::io::{self, Read, Write};
use std::path::Path;

use super::{Blocks, Metadata, QuotientFilter};

const METADATA_SIZE: usize = 112;

impl Metadata {
    fn encode(&self) -> [u8; METADATA_SIZE] {
        let mut bytes = [0; METADATA_SIZE];
        bytes[..8].copy_from_slice(&self.size.to_le_bytes());
        bytes[8..12].copy_from_slice(&self.seed.to_le_bytes());
        let fields = [
            self.nslots,
            self.xnslots,
            self.key_bits,
            self.value_bits,
            self.key_remainder_bits,
            self.bits_per_slot,
            self.range,
            self.nblocks,
            self.nelts,
            self.ndistinct_elts,
            self.noccupied_slots,
            self.num_locks,
        ];
        for (destination, field) in bytes[16..].chunks_exact_mut(8).zip(fields) {
            destination.copy_from_slice(&field.to_le_bytes());
        }
        bytes
    }

    fn decode(bytes: &[u8]) -> io::Result<Self> {
        let word = |offset| u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap());
        let seed = u32::from_le_bytes(bytes[8..12].try_into().unwrap());
        let key_bits = u32::try_from(word(32)).map_err(|_| invalid_archive())?;
        let value_bits = u32::try_from(word(40)).map_err(|_| invalid_archive())?;
        let mut metadata =
            Self::new(word(16), key_bits, value_bits, seed).map_err(|_| invalid_archive())?;
        if metadata.size != word(0)
            || metadata.xnslots != word(24)
            || metadata.key_remainder_bits != word(48)
            || metadata.bits_per_slot != word(56)
            || metadata.range != word(64)
            || metadata.nblocks != word(72)
            || word(96) > metadata.xnslots
        {
            return Err(invalid_archive());
        }
        metadata.nelts = word(80);
        metadata.ndistinct_elts = word(88);
        metadata.noccupied_slots = word(96);
        // Native deserialize recomputes the lock count from the geometry.
        Ok(metadata)
    }
}

fn invalid_archive() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid GQF archive")
}

impl QuotientFilter {
    pub(super) fn blocks(&self) -> &[u8] {
        match &self.blocks {
            Blocks::Owned(bytes) => bytes,
            Blocks::Mapped(mapping) => &mapping[METADATA_SIZE..],
        }
    }

    pub(super) fn blocks_mut(&mut self) -> &mut [u8] {
        match &mut self.blocks {
            Blocks::Owned(bytes) => bytes,
            Blocks::Mapped(mapping) => &mut mapping[METADATA_SIZE..],
        }
    }

    pub(super) fn update_mapped_metadata(&mut self) {
        if let Blocks::Mapped(mapping) = &mut self.blocks {
            mapping[..METADATA_SIZE].copy_from_slice(&self.metadata.encode());
        }
    }

    pub fn write_to(&self, mut writer: impl Write) -> io::Result<()> {
        writer.write_all(&self.metadata.encode())?;
        writer.write_all(self.blocks())
    }

    pub fn read_from(mut reader: impl Read) -> io::Result<Self> {
        let mut bytes = [0; METADATA_SIZE];
        reader.read_exact(&mut bytes)?;
        let metadata = Metadata::decode(&bytes)?;
        let mut blocks = Vec::new();
        blocks
            .try_reserve_exact(metadata.size as usize)
            .map_err(io::Error::other)?;
        // Read in finite chunks so a truncated archive cannot make us touch
        // all the memory advertised by its header.
        let mut buffer = [0; 8192];
        while blocks.len() < metadata.size as usize {
            let count = (metadata.size as usize - blocks.len()).min(buffer.len());
            reader.read_exact(&mut buffer[..count])?;
            blocks.extend_from_slice(&buffer[..count]);
        }
        Ok(Self {
            metadata,
            blocks: Blocks::Owned(blocks),
        })
    }

    /// Writes the native metadata header and packed blocks. Locks are runtime
    /// state and are never serialized.
    pub fn serialize(&self, path: impl AsRef<Path>) -> io::Result<()> {
        self.write_to(File::create(path)?)
    }

    pub fn deserialize(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read_from(File::open(path)?)
    }

    /// Opens a native archive as a writable, file-backed filter.
    ///
    /// # Safety
    /// The caller must guarantee exclusive access to the archive and prevent
    /// truncation, replacement, or other modification while the map exists.
    pub unsafe fn read_mapped(path: impl AsRef<Path>) -> io::Result<Self> {
        let file = OpenOptions::new().read(true).write(true).open(path)?;
        if !file.metadata()?.is_file() {
            return Err(invalid_archive());
        }
        // SAFETY: Covered by the caller's exclusive-file contract.
        let mapping = unsafe { memmap2::MmapMut::map_mut(&file) }?;
        let metadata = Metadata::decode(mapping.get(..METADATA_SIZE).ok_or_else(invalid_archive)?)?;
        if mapping.len().checked_sub(METADATA_SIZE) != Some(metadata.size as usize) {
            return Err(invalid_archive());
        }
        Ok(Self {
            metadata,
            blocks: Blocks::Mapped(mapping),
        })
    }

    /// Flushes a file-backed filter and closes it.
    pub fn close(self) -> io::Result<()> {
        match self.blocks {
            Blocks::Mapped(mapping) => mapping.flush(),
            Blocks::Owned(_) => Ok(()),
        }
    }

    pub fn dump(&self, mut writer: impl Write) -> io::Result<()> {
        let metadata = &self.metadata;
        writeln!(
            writer,
            "{} {} {}",
            metadata.nblocks, metadata.ndistinct_elts, metadata.nelts
        )?;
        let width = 8 * metadata.width();
        for block in self.blocks().chunks_exact(super::BLOCK_HEADER + width) {
            writeln!(writer, "{:<192}", block[0])?;
            for index in 0..64 {
                write!(writer, "{index:02x} ")?;
            }
            writeln!(writer)?;
            for position in [1, 9] {
                let bits = u64::from_le_bytes(block[position..position + 8].try_into().unwrap());
                for index in 0..64 {
                    write!(writer, " {} ", (bits >> index) & 1)?;
                }
                writeln!(writer)?;
            }
            for byte in &block[super::BLOCK_HEADER..] {
                write!(writer, "{byte:02x} ")?;
            }
            writeln!(writer, "\n")?;
        }
        Ok(())
    }
}
