// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::create_dir_all;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;

use crate::common::adt::cyclic_hash::SymmetricCyclicHash;
use crate::common::configs::launch_info::init_libs;
use crate::common::io::dataset_support::dataset_readers::{
    merged_easy_reader, paired_easy_reader, single_easy_reader,
};
use crate::common::io::dataset_support::read_converter::{
    ReadConverter, single_binary_readers_for_libs,
};
use crate::common::io::reads::coverage_filtering_read_wrapper::{
    CoverageFilter, CoverageFilteredRead,
};
use crate::common::io::reads::file_read_flags::{FileReadFlags, OffsetType};
use crate::common::io::reads::io_helper::SingleStream;
use crate::common::io::reads::longest_valid_wrapper::LongestValidRead;
use crate::common::io::reads::osequencestream::{
    OFastaPairedStream, OFastaReadStream, OFastqPairedStream, OFastqReadStream,
};
use crate::common::io::reads::read_stream::ReadStream;
use crate::common::kmer_index::kmer_counting::{
    CqfKmerFilter, estimate_cardinality_upper_bound, fill_coverage_histogram,
};
use crate::common::kmer_index::ph_map::storing_traits::{SimpleStoring, StoringTypeFilter};
use crate::common::library::library::DataSet;
use crate::common::library::library_data::LibraryData;
use crate::common::library::library_fwd::LibraryOrientation;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::utils::filesystem::temporary::make_temp_dir;

use super::{invalid_option, option_number, option_value};

pub const USAGE: &str = "Usage: spades-read-filter -d DATASET [options]
Filter reads by median k-mer multiplicity. A pair is kept if either read passes.
  -d, --dataset PATH    Dataset description in YAML
  -k, --kmer KMER       K-mer length (default: 21)
  -c, --cov COUNT       Exclude reads at or below this median (default: 2)
  -t, --threads COUNT   Worker threads (default: half the available threads)
  -o, --outdir PATH     Output directory (default: .)
  --drop-names          Drop read names and write FASTA
  --drop-quality        Drop quality and write FASTA
  -h, --help            Show help";

pub struct Args {
    pub thr: u32,
    pub k: usize,
    pub dataset_desc: PathBuf,
    pub workdir: PathBuf,
    pub nthreads: usize,
    pub drop_names: bool,
    pub drop_quality: bool,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut result = Args {
        thr: 2,
        k: 21,
        dataset_desc: PathBuf::new(),
        workdir: PathBuf::from("."),
        nthreads: (available / 2).max(1),
        drop_names: false,
        drop_quality: false,
    };
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k" | "--kmer") => {
                result.k = option_number(&mut args, "--kmer", 1..=RtSeq::MAX_SIZE)?
            }
            Some("-c" | "--cov") => result.thr = option_number(&mut args, "--cov", 0..u32::MAX)?,
            Some("-d" | "--dataset") => {
                result.dataset_desc = option_value(&mut args, "--dataset")?.into()
            }
            Some("-t" | "--threads") => {
                result.nthreads = option_number(&mut args, "--threads", 1_usize..)?.min(available)
            }
            Some("-o" | "--outdir") => result.workdir = option_value(&mut args, "--outdir")?.into(),
            Some("--drop-names") => result.drop_names = true,
            Some("--drop-quality") => result.drop_quality = true,
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    if result.dataset_desc.as_os_str().is_empty() {
        return Err(invalid_option("--dataset is required"));
    }
    Ok(Some(result))
}

fn filter_reads<T>(
    input: &mut ReadStream<'_, T>,
    mut write: impl FnMut(&T) -> io::Result<()>,
    filter: &CoverageFilter<SymmetricCyclicHash>,
    buffer_size: usize,
    nthreads: usize,
) -> io::Result<()>
where
    T: Clone + Default + LongestValidRead + CoverageFilteredRead + Sync,
{
    let mut reads = Vec::new();
    let mut keep = Vec::new();
    let mut read_count = 0;
    let mut retained = 0;
    while !input.eof() {
        reads.clear();
        while reads.len() < buffer_size && !input.eof() {
            let mut read = T::default();
            input.read(&mut read)?;
            reads.push(read);
        }
        read_count += reads.len();
        if reads.is_empty() {
            break;
        }
        keep.resize(reads.len(), false);
        let chunk_size = reads.len().div_ceil(nthreads);
        thread::scope(|scope| {
            let mut workers = Vec::new();
            for (reads, keep) in reads.chunks(chunk_size).zip(keep.chunks_mut(chunk_size)) {
                workers.push(scope.spawn(move || {
                    for (read, keep) in reads.iter().zip(keep) {
                        let mut valid = read.clone();
                        valid.retain_longest_valid()?;
                        *keep = valid.check_coverage(filter);
                    }
                    Ok::<(), io::Error>(())
                }));
            }
            for worker in workers {
                worker.join().expect("read filter worker panicked")?;
            }
            Ok::<(), io::Error>(())
        })?;
        for (read, &keep) in reads.iter().zip(&keep) {
            if keep {
                write(read)?;
                retained += 1;
            }
        }
    }
    input.close()?;
    eprintln!("Total {read_count} reads processed, {retained} reads left after filtering");
    Ok(())
}

fn write_singles(
    mut stream: SingleStream,
    output: &Path,
    fasta: bool,
    filter: &CoverageFilter<SymmetricCyclicHash>,
    buffer_size: usize,
    nthreads: usize,
) -> io::Result<()> {
    if fasta {
        let mut writer = OFastaReadStream::new(output)?;
        filter_reads(
            &mut stream,
            |r| writer.write(r),
            filter,
            buffer_size,
            nthreads,
        )?;
        writer.close()
    } else {
        let mut writer = OFastqReadStream::new(output)?;
        filter_reads(
            &mut stream,
            |r| writer.write(r),
            filter,
            buffer_size,
            nthreads,
        )?;
        writer.close()
    }
}

pub fn run(args: Args) -> io::Result<()> {
    const FILTER_READS_BUFFER_SIZE: usize = 1 << 20;
    let threshold = args
        .thr
        .checked_add(1)
        .ok_or_else(|| invalid_option("coverage threshold is too high"))?;
    if args.nthreads == 0 {
        return Err(invalid_option("worker count must be positive"));
    }
    let mut dataset = DataSet::<LibraryData>::from_path(&args.dataset_desc)?;
    create_dir_all(&args.workdir)?;
    let tmp_dir = make_temp_dir(&args.workdir, "binreads")?;
    init_libs(&mut dataset, args.nthreads, tmp_dir.dir())?;
    for lib in dataset.libraries_mut() {
        ReadConverter::convert_to_binary_with_threads(
            lib,
            FileReadFlags::empty(),
            None,
            args.nthreads,
        )?;
    }
    let libs: Vec<_> = (0..dataset.lib_count()).collect();
    let mut readers = single_binary_readers_for_libs(&dataset, &libs, false, true, 0)?;
    let hasher: SymmetricCyclicHash = SymmetricCyclicHash::new(args.k as u32);
    let storing = StoringTypeFilter::<SimpleStoring>::default();
    let estimate = estimate_cardinality_upper_bound(args.k, &mut readers, &hasher, &storing)?;
    let cqf = Arc::new(CqfKmerFilter::new((estimate as f64 * 1.2) as u64 + 1)?);
    fill_coverage_histogram(
        &cqf,
        args.k,
        &hasher,
        &mut readers,
        u64::from(threshold),
        &storing,
    )?;
    readers.close()?;
    let filter = CoverageFilter::new(args.k, hasher, cqf, threshold);

    let mut output_dataset = DataSet::<LibraryData>::default();
    let fasta = args.drop_names || args.drop_quality;
    let extension = if fasta { "fasta" } else { "fastq" };
    let flags = FileReadFlags::new(
        OffsetType::PhredOffset,
        !args.drop_names,
        !args.drop_names,
        !args.drop_quality,
        false,
    );
    for (i, input) in dataset.libraries().iter().enumerate() {
        eprintln!("Filtering library {i}");
        let index = i + 1;
        let mut output = input.clone();
        output.clear();
        output.data_mut().clear();
        if input.has_paired() {
            let mut reader = paired_easy_reader(input, false, 0, false, false, flags)?;
            let left = PathBuf::from(format!("{index}.1.{extension}"));
            let right = PathBuf::from(format!("{index}.2.{extension}"));
            if fasta {
                let mut writer = OFastaPairedStream::new(
                    args.workdir.join(&left),
                    args.workdir.join(&right),
                    LibraryOrientation::Undefined,
                )?;
                filter_reads(
                    &mut reader,
                    |r| writer.write(r),
                    &filter,
                    FILTER_READS_BUFFER_SIZE,
                    args.nthreads,
                )?;
                writer.close()?;
            } else {
                let mut writer = OFastqPairedStream::new(
                    args.workdir.join(&left),
                    args.workdir.join(&right),
                    LibraryOrientation::Undefined,
                )?;
                filter_reads(
                    &mut reader,
                    |r| writer.write(r),
                    &filter,
                    FILTER_READS_BUFFER_SIZE,
                    args.nthreads,
                )?;
                writer.close()?;
            }
            output.push_back_paired(left, right);
        }
        if input.has_single() {
            let reader = single_easy_reader(input, false, false, false, flags)?;
            let path = PathBuf::from(format!("{index}.s.{extension}"));
            write_singles(
                reader,
                &args.workdir.join(&path),
                fasta,
                &filter,
                FILTER_READS_BUFFER_SIZE,
                args.nthreads,
            )?;
            output.push_back_single(path);
        }
        if input.has_merged() {
            let reader = merged_easy_reader(input, false, false, flags)?;
            let path = PathBuf::from(format!("{index}.m.{extension}"));
            write_singles(
                reader,
                &args.workdir.join(&path),
                fasta,
                &filter,
                FILTER_READS_BUFFER_SIZE,
                args.nthreads,
            )?;
            output.push_back_merged(path);
        }
        output_dataset.push_back(output);
    }
    output_dataset.save(args.workdir.join("dataset.yaml"))
}
