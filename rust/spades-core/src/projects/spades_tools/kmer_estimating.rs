// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::io;
use std::path::PathBuf;
use std::thread;

use crate::common::adt::cyclic_hash::SymmetricCyclicHash;
use crate::common::io::dataset_support::dataset_readers::single_easy_reader;
use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::io_helper::SingleStreams;
use crate::common::kmer_index::kmer_counting::estimate_cardinality_for_one_stream_with_threads;
use crate::common::kmer_index::ph_map::storing_traits::{SimpleStoring, StoringTypeFilter};
use crate::common::library::library::DataSet;
use crate::common::library::library_data::LibraryData;
use crate::common::sequence::rtseq::RtSeq;

use super::{invalid_option, option_value};

pub const USAGE: &str = "Usage: spades-kmer-estimating -d DATASET [-k KMER] [-t THREADS]
Estimate k-mer cardinality without generating reverse-complement reads.
  -d, --dataset PATH    Dataset description in YAML
  -k, --kmer KMER       K-mer length (default: 21)
  -t, --threads COUNT   Worker threads (default: half the available threads)
  -h, --help            Show help";

pub struct Args {
    pub k: u32,
    pub dataset_desc: PathBuf,
    pub nthreads: usize,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut k = 21;
    let mut dataset_desc = None;
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut nthreads = (available / 2).max(1);
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k" | "--kmer") => {
                k = option_value(&mut args, "--kmer")?
                    .to_str()
                    .and_then(|value| value.parse::<u32>().ok())
                    .filter(|&value| (1..=RtSeq::MAX_SIZE).contains(&(value as usize)))
                    .ok_or_else(|| {
                        invalid_option(format!("--kmer must be between 1 and {}", RtSeq::MAX_SIZE))
                    })?;
            }
            Some("-d" | "--dataset") => {
                dataset_desc = Some(option_value(&mut args, "--dataset")?.into());
            }
            Some("-t" | "--threads") => {
                nthreads = option_value(&mut args, "--threads")?
                    .to_str()
                    .and_then(|value| value.parse::<usize>().ok())
                    .filter(|&value| value != 0)
                    .ok_or_else(|| invalid_option("--threads must be a positive integer"))?
                    .min(available);
            }
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    Ok(Some(Args {
        k,
        dataset_desc: dataset_desc.ok_or_else(|| invalid_option("--dataset is required"))?,
        nthreads,
    }))
}

pub fn run(args: Args) -> io::Result<()> {
    eprintln!("K-mer length set to {}", args.k);
    eprintln!("# of threads to use: {}", args.nthreads);
    let dataset = DataSet::<LibraryData>::from_path(args.dataset_desc)?;
    let mut streams = SingleStreams::default();
    for lib in dataset.libraries() {
        streams.push_back(single_easy_reader(
            lib,
            false,
            true,
            true,
            FileReadFlags::default(),
        )?);
    }

    let hasher: SymmetricCyclicHash = SymmetricCyclicHash::new(args.k);
    let filter = StoringTypeFilter::<SimpleStoring>::default();
    let estimated = estimate_cardinality_for_one_stream_with_threads(
        args.k as usize,
        &mut streams,
        &hasher,
        &filter,
        args.nthreads,
    )?;
    streams.close()?;
    println!("Kmer number estimation: {estimated}");
    Ok(())
}
