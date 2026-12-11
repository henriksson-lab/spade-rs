// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs;
use std::io;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;

use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::io_helper::easy_stream;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::kmer_index::kmer_mph::kmer_buckets::KmerSegmentPolicy;
use crate::common::kmer_index::kmer_mph::kmer_index_builder::{KmerCounter, KmerDiskCounter};
use crate::common::kmer_index::kmer_mph::kmer_splitter::{
    KmerSortingSplitter, KmerSplitter, RawKmers,
};
use crate::common::kmer_index::kmer_mph::kmer_splitters::fill_sequence;
use crate::common::kmer_index::ph_map::storing_traits::{SimpleStoring, StoringTypeFilter};
use crate::common::library::library::DataSet;
use crate::common::library::library_fwd::NoData;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::utils::filesystem::temporary::{TmpDir, make_temp_dir};

use super::{invalid_option, option_number, option_value};

pub const USAGE: &str = "Usage: spades-kmercount [options] [INPUT ...]
Write the distinct k-mers of reads and their reverse complements to final_kmers.
Records consist of packed 2-bit nucleotides, padded to a multiple of 64 bits.
  -k, --kmer KMER     K-mer length (default: 21)
  -d, --dataset PATH  Dataset in YAML, taking precedence over input files
  -t, --threads COUNT Worker threads (default: all available threads)
  -w, --workdir PATH  Working directory (default: .)
  -b, --bufsize BYTES Sorting buffer size per thread (default: 536870912)
  -h, --help          Show help";

pub struct Args {
    pub nthreads: usize,
    pub k: usize,
    pub workdir: PathBuf,
    pub dataset: Option<PathBuf>,
    pub read_buffer_size: usize,
    pub input: Vec<PathBuf>,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut result = Args {
        nthreads: thread::available_parallelism().map_or(1, usize::from),
        k: 21,
        workdir: PathBuf::from("."),
        dataset: None,
        read_buffer_size: 536_870_912,
        input: Vec::new(),
    };
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k" | "--kmer") => {
                result.k = option_number(&mut args, "--kmer", 1..=RtSeq::MAX_SIZE)?
            }
            Some("-d" | "--dataset") => {
                result.dataset = Some(option_value(&mut args, "--dataset")?.into())
            }
            Some("-t" | "--threads") => {
                result.nthreads = option_number(&mut args, "--threads", 1..)?
            }
            Some("-w" | "--workdir") => {
                result.workdir = option_value(&mut args, "--workdir")?.into()
            }
            Some("-b" | "--bufsize") => {
                result.read_buffer_size = option_number(&mut args, "--bufsize", ..)?
            }
            Some("-h" | "--help") => return Ok(None),
            Some("--") => {
                result.input.extend(args.map(PathBuf::from));
                break;
            }
            Some(option) if option.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ => result.input.push(option.into()),
        }
    }
    if result.input.is_empty() && result.dataset.is_none() {
        return Err(invalid_option("no input files were specified"));
    }
    Ok(Some(result))
}

struct ParallelSortingSplitter {
    sorting: KmerSortingSplitter<RtSeq>,
    files: Vec<PathBuf>,
    read_buffer_size: usize,
}

impl ParallelSortingSplitter {
    fn new(workdir: TmpDir, k: usize, files: Vec<PathBuf>, read_buffer_size: usize) -> Self {
        Self {
            sorting: KmerSortingSplitter::new(workdir, k),
            files,
            read_buffer_size,
        }
    }
}

impl KmerSplitter<RtSeq> for ParallelSortingSplitter {
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers> {
        const READS_PER_LANE: usize = 64;
        let out = self
            .sorting
            .prepare_buffers(num_files, nthreads, self.read_buffer_size)?;
        let k = self.sorting.k();
        let filter = StoringTypeFilter::<SimpleStoring>::default();
        let mut batches = vec![Vec::with_capacity(READS_PER_LANE); nthreads];
        let mut processed = 0;
        for path in &self.files {
            eprintln!("Processing {}", path.display());
            let mut reader = easy_stream(path, true, true, FileReadFlags::default())?;
            while !reader.eof() {
                for batch in &mut batches {
                    batch.clear();
                    while batch.len() < READS_PER_LANE && !reader.eof() {
                        let mut read = SingleRead::default();
                        reader.read(&mut read)?;
                        batch.push(read.sequence(false));
                    }
                }
                let full = AtomicBool::new(false);
                processed += self.sorting.for_each_lane(&mut batches, |lane, batch| {
                    for sequence in batch.iter() {
                        if fill_sequence(sequence, k, &filter, |kmer| lane.push_sequence(kmer)) {
                            full.store(true, Ordering::Relaxed);
                        }
                    }
                    Ok(batch.len())
                })?;
                if full.load(Ordering::Relaxed) {
                    self.sorting.dump_buffers(&out)?;
                }
            }
            reader.close()?;
            self.sorting.dump_buffers(&out)?;
        }
        eprintln!("Total {processed} reads processed");
        self.sorting.clear_buffers();
        Ok(out)
    }

    fn kmer_size(&self) -> usize {
        self.sorting.kmer_size()
    }

    fn k(&self) -> usize {
        self.sorting.k()
    }

    fn bucket_policy(&self) -> KmerSegmentPolicy<RtSeq> {
        self.sorting.bucket_policy()
    }
}

pub fn run(args: Args) -> io::Result<()> {
    if !(1..=RtSeq::MAX_SIZE).contains(&args.k) || args.nthreads == 0 {
        return Err(invalid_option(
            "k-mer length or worker count is out of range",
        ));
    }
    let files = if let Some(path) = args.dataset {
        let dataset = DataSet::<NoData>::from_path(path)?;
        dataset.reads().map(PathBuf::from).collect()
    } else {
        args.input
    };
    let tempdir = make_temp_dir(&args.workdir, "kmercount")?;
    let splitter =
        ParallelSortingSplitter::new(tempdir.clone(), args.k, files, args.read_buffer_size);
    let mut counter = KmerDiskCounter::new(tempdir, splitter)?;
    let kmers = counter.count_all(16, args.nthreads, true)?;
    let final_kmers = kmers.final_kmers()?;
    let output = args.workdir.join("final_kmers");
    fs::rename(final_kmers.path(), &output)?;
    eprintln!("K-mer counting done, kmers saved to {}", output.display());
    Ok(())
}
