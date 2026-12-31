use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};

use bwa_mem2_pure_rs::mem_api::{MemAligner, PairedRead, SingleRead};
use flate2::bufread::MultiGzDecoder;

use crate::common::io::reads::kseq::{Kseq, KseqRead};

/// A loaded BWA-MEM2 reference and its reusable mapping workspace.
pub struct ReferenceIndex {
    aligner: MemAligner,
}

impl ReferenceIndex {
    /// Builds the BWA-MEM2 nucleotide index in memory.
    pub fn build(reference: &Path, threads: usize) -> io::Result<Self> {
        thread_count(threads)?;
        let aligner = MemAligner::from_fasta(open_text(reference)?, threads).map_err(to_io)?;
        Ok(Self { aligner })
    }

    /// Loads a previously built BWA-MEM2 index.
    pub fn open(prefix: &Path) -> io::Result<Self> {
        let aligner = MemAligner::new(prefix, 1).map_err(to_io)?;
        Ok(Self { aligner })
    }

    /// Writes SAM for one single-end or interlaced file, or two mate files.
    pub fn map_files(
        &mut self,
        reads: &[&Path],
        interlaced: bool,
        threads: usize,
        output: &Path,
    ) -> io::Result<()> {
        let (first, second) = match reads {
            [first] => (*first, None),
            [first, second] if !interlaced => (*first, Some(*second)),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid BWA-MEM2 read set",
                ));
            }
        };
        if reads.contains(&output) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the BWA-MEM2 output path is also a read input",
            ));
        }
        let mut first = Kseq::new(open_text(first)?);
        let mut second = second
            .map(|path| open_text(path).map(Kseq::new))
            .transpose()?;
        self.aligner.opt_mut().n_threads = thread_count(threads)?;
        let batch_bases = self.aligner.batch_bases();
        let parent = output.parent().filter(|path| !path.as_os_str().is_empty());
        let mut temp = tempfile::NamedTempFile::new_in(parent.unwrap_or_else(|| Path::new(".")))?;
        {
            let mut writer = BufWriter::with_capacity(1 << 20, temp.as_file_mut());
            let header = self.aligner.sam_header().map_err(to_io)?;
            writer.write_all(header.as_bytes())?;
            loop {
                let batch = read_batch(&mut first, second.as_mut(), batch_bases)?;
                if batch.is_empty() {
                    break;
                }
                let sam = if second.is_some() {
                    self.map_pairs(&batch)?
                } else if interlaced {
                    self.map_interlaced(&batch)?
                } else {
                    let reads: Vec<_> = batch.iter().map(Read::single).collect();
                    self.aligner.align_single(&reads).map_err(to_io)?
                };
                for records in sam {
                    writer.write_all(records.as_bytes())?;
                }
            }
            writer.flush()?;
        }
        temp.persist(output)
            .map(|_| ())
            .map_err(|error| error.error)
    }

    fn map_pairs(&mut self, batch: &[Read]) -> io::Result<Vec<String>> {
        let pairs = batch
            .chunks_exact(2)
            .map(|mates| {
                if mates[0].name != mates[1].name {
                    return Err(invalid_data(format!(
                        "paired reads have different names: {} and {}",
                        mates[0].name, mates[1].name
                    )));
                }
                Ok(pair(&mates[0], &mates[1]))
            })
            .collect::<io::Result<Vec<_>>>()?;
        self.aligner.align_paired(&pairs).map_err(to_io)
    }

    /// Like BWA-MEM2's smart pairing: adjacent reads of the same name are mates, the others are
    /// single. Each group is aligned separately, and the input order restored.
    fn map_interlaced(&mut self, batch: &[Read]) -> io::Result<Vec<String>> {
        let mut singles = Vec::new();
        let mut single_ids = Vec::new();
        let mut pairs = Vec::new();
        let mut pair_ids = Vec::new();
        let mut id = 0;
        while let Some(read) = batch.get(id) {
            match batch.get(id + 1).filter(|mate| mate.name == read.name) {
                Some(mate) => {
                    pairs.push(pair(read, mate));
                    pair_ids.extend([id, id + 1]);
                    id += 2;
                }
                None => {
                    singles.push(read.single());
                    single_ids.push(id);
                    id += 1;
                }
            }
        }
        let single_sam = self.aligner.align_single(&singles).map_err(to_io)?;
        let pair_sam = self.aligner.align_paired(&pairs).map_err(to_io)?;
        let mut sam = vec![String::new(); batch.len()];
        for (id, records) in single_ids
            .into_iter()
            .zip(single_sam)
            .chain(pair_ids.into_iter().zip(pair_sam))
        {
            sam[id] = records;
        }
        Ok(sam)
    }
}

struct Read {
    name: String,
    sequence: Vec<u8>,
    /// Empty for FASTA.
    quality: Vec<u8>,
}

impl Read {
    fn single(&self) -> SingleRead<'_> {
        SingleRead {
            name: &self.name,
            seq: &self.sequence,
            qual: &self.quality,
        }
    }
}

fn pair<'a>(first: &'a Read, second: &'a Read) -> PairedRead<'a> {
    PairedRead {
        name: &first.name,
        r1: &first.sequence,
        q1: &first.quality,
        r2: &second.sequence,
        q2: &second.quality,
    }
}

type Reader = Kseq<Box<dyn BufRead>>;

/// Reads whole pairs until there are `batch_bases` bases, as BWA-MEM2 does. The batches affect
/// the estimated insert size. Mates of two files alternate.
fn read_batch(
    first: &mut Reader,
    mut second: Option<&mut Reader>,
    batch_bases: u64,
) -> io::Result<Vec<Read>> {
    let mut batch = Vec::new();
    let mut bases = 0;
    while bases < batch_bases || !batch.len().is_multiple_of(2) {
        let read = next_read(first)?;
        if let Some(second) = second.as_deref_mut() {
            match (read, next_read(second)?) {
                (Some(read), Some(mate)) => {
                    bases += (read.sequence.len() + mate.sequence.len()) as u64;
                    batch.extend([read, mate]);
                }
                (None, None) => break,
                _ => {
                    eprintln!("Warning: the two read files have different numbers of reads.");
                    break;
                }
            }
        } else if let Some(read) = read {
            bases += read.sequence.len() as u64;
            batch.push(read);
        } else {
            break;
        }
    }
    Ok(batch)
}

fn next_read(reader: &mut Reader) -> io::Result<Option<Read>> {
    let is_fastq = match reader.read()? {
        KseqRead::Eof => return Ok(None),
        KseqRead::Record => reader.is_fastq(),
        KseqRead::TruncatedQuality => {
            let name = String::from_utf8_lossy(&reader.record().name);
            return Err(invalid_data(format!("read {name} has truncated qualities")));
        }
    };
    let record = reader.record();
    // Drop the mate number, as BWA-MEM2 does.
    let name = match record.name.as_slice() {
        [name @ .., b'/', b'0'..=b'9'] if !name.is_empty() => name,
        name => name,
    };
    let quality = record.quality.as_deref().filter(|_| is_fastq);
    Ok(Some(Read {
        name: String::from_utf8(name.to_vec())
            .map_err(|_| invalid_data("a read name is not valid UTF-8".to_string()))?,
        sequence: record.sequence.clone(),
        quality: quality.unwrap_or_default().to_vec(),
    }))
}

/// Opens a text file, plain or gzip.
fn open_text(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let mut input = BufReader::with_capacity(1 << 16, File::open(path)?);
    let gzip = input.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    Ok(if gzip {
        Box::new(BufReader::with_capacity(
            1 << 16,
            MultiGzDecoder::new(input),
        ))
    } else {
        Box::new(input)
    })
}

fn thread_count(threads: usize) -> io::Result<i32> {
    i16::try_from(threads)
        .ok()
        .filter(|&n| n > 0)
        .map(i32::from)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid BWA-MEM2 thread count"))
}

fn invalid_data(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn to_io(error: bwa_mem2_pure_rs::Error) -> io::Error {
    io::Error::other(format!("BWA-MEM2 failed: {error}"))
}
