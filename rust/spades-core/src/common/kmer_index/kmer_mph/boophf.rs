//! Adapter from SPAdes' packed k-mer records to the vendored BooPHF algorithm.

use std::io::{self, Read, Write};

use bytemuck::{Pod, cast_slice};
use spades_boophf::Mphf;
use xxhash_rust::xxh3::xxh3_128;

use super::kmer_index::MphfBackend;

pub struct Boophf(Mphf);

impl Boophf {
    pub fn build<T: Pod>(words: &[T], words_per_record: usize) -> io::Result<Self> {
        Self::build_ranges(&[words], words_per_record, 1)
    }

    /// Builds a segment from complete packed record ranges without copying the
    /// input records or materializing an additional array of digests.
    pub fn build_ranges<T: Pod>(
        ranges: &[&[T]],
        words_per_record: usize,
        threads: u32,
    ) -> io::Result<Self> {
        let record_bytes = words_per_record
            .checked_mul(size_of::<T>())
            .filter(|&size| size != 0)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "invalid k-mer record width")
            })?;
        let packed_ranges: Vec<_> = ranges
            .iter()
            .map(|&words| cast_slice::<T, u8>(words))
            .collect();
        let threads = threads as usize;
        // Keep the XXH3 short-input path specialized for the common k-mer widths.
        match record_bytes {
            8 => Mphf::build_packed(&packed_ranges, 8, threads, hash_fixed_record::<8>),
            16 => Mphf::build_packed(&packed_ranges, 16, threads, hash_fixed_record::<16>),
            _ => Mphf::build_packed(&packed_ranges, record_bytes, threads, hash_record),
        }
        .map(Self)
    }
}

fn hash_record(record: &[u8]) -> [u64; 2] {
    let hash = xxh3_128(record);
    [(hash >> 64) as u64, hash as u64]
}

fn hash_fixed_record<const N: usize>(record: &[u8]) -> [u64; 2] {
    // build_packed validates the ranges and yields exact-width slices.
    let record: &[u8; N] = record.try_into().expect("BooPHF packed record width");
    hash_record(record)
}

impl MphfBackend for Boophf {
    fn lookup(&self, (high, low): (u64, u64)) -> u64 {
        self.0.lookup_hash([high, low])
    }

    fn size(&self) -> usize {
        self.0.size() as usize
    }

    fn mem_size(&self) -> usize {
        self.0.mem_size() as usize
    }

    fn save(&self, writer: &mut impl Write) -> io::Result<()> {
        self.0.save(writer)
    }

    fn load(reader: &mut impl Read) -> io::Result<Self> {
        Mphf::load(reader).map(Self)
    }
}
