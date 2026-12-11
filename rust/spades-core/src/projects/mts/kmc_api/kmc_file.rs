use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use crate::common::io::append_suffix;
use crate::common::sequence::rtseq::RtSeq;

const KMC1: u32 = 0;
const KMC2: u32 = 0x200;
const MAGIC_SIZE: u64 = 4;

fn invalid_kmc(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn check_magic(file: &mut File, magic: &[u8; 4]) -> io::Result<u64> {
    let length = file.metadata()?.len();
    if length < 2 * MAGIC_SIZE {
        return Err(invalid_kmc("KMC file is truncated"));
    }
    let mut buffer = [0; 4];
    file.read_exact(&mut buffer)?;
    if &buffer != magic {
        return Err(invalid_kmc("invalid KMC file marker"));
    }
    file.seek(SeekFrom::End(-(MAGIC_SIZE as i64)))?;
    file.read_exact(&mut buffer)?;
    if &buffer != magic {
        return Err(invalid_kmc("invalid KMC file end marker"));
    }
    Ok(length)
}

fn read_u64(input: &mut impl Read) -> io::Result<u64> {
    let mut bytes = [0; 8];
    input.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

struct Header {
    k: usize,
    prefix_len: usize,
    suffix_bytes: usize,
    counter_bytes: usize,
    floating_count: bool,
    min_count: u32,
    max_count: u32,
    total_kmers: u64,
    prefix_entries: u64,
    prefixes_per_bin: u64,
}

impl Header {
    fn read(file: &mut File, filename: &Path) -> io::Result<Self> {
        let length = check_magic(file, b"KMCP")?;
        if length < 12 {
            return Err(invalid_kmc("missing KMC prefix header"));
        }
        file.seek(SeekFrom::End(-12))?;
        let mut trailer = [0; 8];
        file.read_exact(&mut trailer)?;
        let version = u32::from_le_bytes(trailer[..4].try_into().unwrap());
        let header_len = u32::from_le_bytes(trailer[4..].try_into().unwrap()) as usize;
        let (param_len, min_index, min_header_len) = match version {
            KMC1 => (32, 4, 32),
            KMC2 => (36, 5, 40),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!(
                        "unsupported KMC format version {version:#x} in {}",
                        filename.display()
                    ),
                ));
            }
        };
        let header_start = length
            .checked_sub(header_len as u64 + 8)
            .filter(|&start| start >= MAGIC_SIZE && header_len >= min_header_len)
            .ok_or_else(|| invalid_kmc("invalid KMC header length"))?;
        file.seek(SeekFrom::Start(header_start))?;
        let mut params = [0; 36];
        file.read_exact(&mut params[..param_len])?;
        let get_param = |i: usize| u32::from_le_bytes(params[i * 4..(i + 1) * 4].try_into().unwrap());
        let k = get_param(0) as usize;
        let mode = get_param(1);
        let counter_bytes = get_param(2) as usize;
        let prefix_len = get_param(3) as usize;
        let suffix_len = k
            .checked_sub(prefix_len)
            .ok_or_else(|| invalid_kmc("KMC prefix exceeds k-mer length"))?;
        if !(1..=RtSeq::MAX_SIZE).contains(&k)
            || prefix_len > 31
            || suffix_len % 4 != 0
            || counter_bytes > 4
            || mode > 1
            || (mode == 1 && counter_bytes != 4)
        {
            return Err(invalid_kmc("unsupported KMC record layout"));
        }
        let min_count = get_param(min_index);
        let max_count = get_param(min_index + 1);
        let total_kmers = u64::from_le_bytes(params[param_len - 8..param_len].try_into().unwrap());
        let prefixes_per_bin = 1_u64 << (2 * prefix_len);
        let lookup_bytes = if version == KMC2 {
            let signature_len = get_param(4);
            let signature_bytes = (signature_len <= 30)
                .then(|| ((1_u64 << (2 * signature_len)) + 1) * 4)
                .ok_or_else(|| invalid_kmc("invalid KMC signature length"))?;
            header_start.checked_sub(MAGIC_SIZE + signature_bytes + 8)
        } else {
            header_start.checked_sub(MAGIC_SIZE)
        }
        .ok_or_else(|| invalid_kmc("missing KMC prefix lookup table"))?;
        let prefix_entries = lookup_bytes / 8;
        if lookup_bytes % 8 != 0
            || prefix_entries == 0
            || prefix_entries % prefixes_per_bin != 0
            || (version == KMC1 && prefix_entries != prefixes_per_bin)
        {
            return Err(invalid_kmc("invalid KMC prefix lookup table size"));
        }
        Ok(Self {
            k,
            prefix_len,
            suffix_bytes: suffix_len / 4,
            counter_bytes,
            floating_count: mode == 1,
            min_count,
            max_count,
            total_kmers,
            prefix_entries,
            prefixes_per_bin,
        })
    }
}

/// Sequential reader for the KMC1 and KMC2 prefix and suffix database formats.
pub struct KmcFile {
    header: Header,
    lookup: BufReader<File>,
    suffixes: BufReader<File>,
    prefix_index: u64,
    next_boundary: u64,
    record_index: u64,
}

impl KmcFile {
    pub fn open_for_listing(prefix: &Path) -> io::Result<Self> {
        let prefix_file = append_suffix(prefix, ".kmc_pre");
        let mut lookup = File::open(&prefix_file)?;
        let header = Header::read(&mut lookup, &prefix_file)?;
        lookup.seek(SeekFrom::Start(MAGIC_SIZE))?;
        let mut lookup = BufReader::new(lookup);
        if read_u64(&mut lookup)? != 0 {
            return Err(invalid_kmc("KMC prefix offsets must begin at zero"));
        }
        let next_boundary = if header.prefix_entries > 1 {
            read_u64(&mut lookup)?
        } else {
            header.total_kmers
        };
        if next_boundary > header.total_kmers {
            return Err(invalid_kmc("KMC prefix offset exceeds record count"));
        }
        let mut suffixes = File::open(append_suffix(prefix, ".kmc_suf"))?;
        let length = check_magic(&mut suffixes, b"KMCS")?;
        let expected = header
            .total_kmers
            .checked_mul((header.suffix_bytes + header.counter_bytes) as u64)
            .and_then(|bytes| bytes.checked_add(2 * MAGIC_SIZE));
        if Some(length) != expected {
            return Err(invalid_kmc(
                "KMC suffix length does not match the record count",
            ));
        }
        suffixes.seek(SeekFrom::Start(MAGIC_SIZE))?;
        Ok(Self {
            header,
            lookup,
            suffixes: BufReader::new(suffixes),
            prefix_index: 0,
            next_boundary,
            record_index: 0,
        })
    }

    pub fn k(&self) -> usize {
        self.header.k
    }

    fn advance_to_record_prefix(&mut self) -> io::Result<u64> {
        while self.record_index >= self.next_boundary {
            self.prefix_index += 1;
            let boundary = if self.prefix_index + 1 < self.header.prefix_entries {
                read_u64(&mut self.lookup)?
            } else {
                self.header.total_kmers
            };
            if boundary < self.next_boundary || boundary > self.header.total_kmers {
                return Err(invalid_kmc("invalid KMC prefix lookup offset"));
            }
            self.next_boundary = boundary;
        }
        Ok(self.prefix_index % self.header.prefixes_per_bin)
    }

    pub fn read_next_kmer(&mut self) -> io::Result<Option<(RtSeq, u32)>> {
        let mut suffix = [0; RtSeq::MAX_SIZE.div_ceil(4)];
        while self.record_index < self.header.total_kmers {
            let prefix = self.advance_to_record_prefix()?;
            let suffix = &mut suffix[..self.header.suffix_bytes];
            self.suffixes.read_exact(suffix)?;
            let mut counter = [0; 4];
            self.suffixes
                .read_exact(&mut counter[..self.header.counter_bytes])?;
            self.record_index += 1;
            let count = if self.header.counter_bytes == 0 {
                1
            } else {
                u32::from_le_bytes(counter)
            };
            let eligible = if self.header.floating_count {
                let value = f32::from_bits(count);
                value >= self.header.min_count as f32 && value <= self.header.max_count as f32
            } else {
                (self.header.min_count..=self.header.max_count).contains(&count)
            };
            if !eligible {
                continue;
            }
            let mut digits = [0; RtSeq::MAX_SIZE];
            let (left, right) = digits[..self.header.k].split_at_mut(self.header.prefix_len);
            for (i, base) in left.iter_mut().rev().enumerate() {
                *base = ((prefix >> (2 * i)) & 3) as u8;
            }
            for (&byte, bases) in suffix.iter().zip(right.chunks_exact_mut(4)) {
                for (i, base) in bases.iter_mut().rev().enumerate() {
                    *base = (byte >> (2 * i)) & 3;
                }
            }
            return Ok(Some((
                RtSeq::from_sequence(self.header.k, &digits[..self.header.k], 0),
                count,
            )));
        }
        Ok(None)
    }
}
