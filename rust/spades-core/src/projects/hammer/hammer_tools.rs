// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::ffi::{OsStr, OsString};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::ops::AddAssign;
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::io::reads::single_read::SingleRead;
use crate::common::library::library::DataSet;

use super::config_struct_hammer::HammerConfig;
use super::globals::QualityProbabilities;
use super::kmer_data::{HammerReadStream, KmerData, trimmed_read_range};
use super::kmer_stat::{K, Kmer};
use super::read_corrector::ReadCorrector;

pub fn initialize_sub_kmer_positions(tau: u32) -> Vec<usize> {
    let parts = tau as usize + 1;
    (0..=parts).map(|part| part * K / parts).collect()
}

fn iteration_string(iteration: impl ToString) -> String {
    let value = iteration.to_string();
    if value.len() == 2 {
        value
    } else {
        format!("0{value}")
    }
}

pub fn get_filename(directory: &Path, suffix: &str) -> PathBuf {
    directory.join(suffix)
}

pub fn get_iteration_filename(directory: &Path, iteration: u32, suffix: &str) -> PathBuf {
    directory.join(format!("{}.{suffix}", iteration_string(iteration)))
}

pub fn get_numbered_filename(directory: &Path, suffix: &str, number: i32) -> PathBuf {
    directory.join(format!("{suffix}.{number}"))
}

pub fn get_numbered_iteration_filename(
    directory: &Path,
    iteration: i32,
    suffix: &str,
    number: i32,
) -> PathBuf {
    directory.join(format!("{}.{suffix}.{number}", iteration_string(iteration)))
}

pub fn get_numbered_iteration_filename_with_suffix(
    directory: &Path,
    iteration: i32,
    suffix: &str,
    number: i32,
    trailing_suffix: &str,
) -> PathBuf {
    directory.join(format!(
        "{}.{suffix}.{number}.{trailing_suffix}",
        iteration_string(iteration)
    ))
}

pub fn get_reads_filename(
    directory: &Path,
    source: &Path,
    iteration: u32,
    suffix: &str,
) -> PathBuf {
    let mut name = source.file_stem().unwrap_or_default().to_os_string();
    name.push(format!("{}.{suffix}", iteration_string(iteration)));
    directory.join(name)
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CorrectionStats {
    pub changed_reads: usize,
    pub changed_nucleotides: usize,
    pub uncorrected_nucleotides: usize,
    pub total_nucleotides: usize,
}

impl AddAssign for CorrectionStats {
    fn add_assign(&mut self, rhs: Self) {
        self.changed_reads += rhs.changed_reads;
        self.changed_nucleotides += rhs.changed_nucleotides;
        self.uncorrected_nucleotides += rhs.uncorrected_nucleotides;
        self.total_nucleotides += rhs.total_nucleotides;
    }
}

fn correction_threads(config: &HammerConfig) -> usize {
    config
        .correct_nthreads
        .min(config.general_max_nthreads)
        .max(1) as usize
}

fn read_buffer_size(config: &HammerConfig) -> io::Result<usize> {
    correction_threads(config)
        .checked_mul(config.correct_readbuffer as usize)
        .filter(|&size| size != 0)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid Hammer correction read buffer size",
            )
        })
}

pub fn correct_reads_batch(
    results: &mut [bool],
    reads: &mut [SingleRead],
    data: &KmerData,
    config: &HammerConfig,
) -> io::Result<CorrectionStats> {
    assert_eq!(results.len(), reads.len());
    let probabilities = QualityProbabilities::default();
    let corrector = ReadCorrector::new(
        |kmer: &Kmer| {
            let index = data.checking_seq_idx(*kmer);
            (index != usize::MAX).then(|| data[index])
        },
        &probabilities,
        config.correct_stats,
    );

    let chunk_size = reads.len().div_ceil(correction_threads(config)).max(1);
    thread::scope(|scope| {
        let tasks: Vec<_> = reads
            .chunks_mut(chunk_size)
            .zip(results.chunks_mut(chunk_size))
            .map(|(reads, results)| {
                let corrector = &corrector;
                scope.spawn(move || {
                    for (result, read) in results.iter_mut().zip(reads) {
                        *result = read.size() >= K
                            && corrector.correct_one_read(
                                read,
                                config.correct_use_threshold,
                                config.bayes_discard_only_singletons,
                                config.correct_discard_bad,
                            )?;
                    }
                    Ok::<_, io::Error>(())
                })
            })
            .collect();
        for task in tasks {
            task.join()
                .expect("Hammer read correction worker panicked")?;
        }
        Ok::<_, io::Error>(())
    })?;

    Ok(CorrectionStats {
        changed_reads: corrector.changed_reads(),
        changed_nucleotides: corrector.changed_nucleotides(),
        uncorrected_nucleotides: corrector.uncorrected_nucleotides(),
        total_nucleotides: corrector.total_nucleotides(),
    })
}

#[derive(Clone, Copy)]
struct Trimming {
    left: usize,
    right: usize,
}

fn trim_read(read: SingleRead, threshold: i32) -> io::Result<(SingleRead, Trimming)> {
    let range = trimmed_read_range(&read, threshold);
    if range.len() == read.size() {
        return Ok((read, Trimming { left: 0, right: 0 }));
    }
    let trimming = if range.is_empty() {
        Trimming { left: 0, right: 0 }
    } else {
        Trimming {
            left: range.start,
            right: read.size() - range.end,
        }
    };
    let quality = read.get_quality_string();
    let sliced_quality = if quality.is_empty() {
        Vec::new()
    } else {
        quality[range.clone()].to_vec()
    };
    let read = SingleRead::with_quality(
        read.name().to_vec(),
        read.comment().to_vec(),
        read.get_sequence_string()[range].to_vec(),
        sliced_quality,
        (0, 0),
        false,
    )?;
    Ok((read, trimming))
}

fn write_fastq(
    output: &mut dyn Write,
    read: &SingleRead,
    trimming: Trimming,
    offset: u8,
) -> io::Result<()> {
    output.write_all(b"@")?;
    output.write_all(read.name())?;
    output.write_all(b"\n")?;
    output.write_all(&vec![b'N'; trimming.left])?;
    output.write_all(read.get_sequence_string())?;
    output.write_all(&vec![b'N'; trimming.right])?;
    output.write_all(b"\n+")?;
    output.write_all(read.name())?;
    if trimming.left > 0 {
        write!(output, " ltrim={}", trimming.left)?;
    }
    if trimming.right > 0 {
        write!(output, " rtrim={}", trimming.right)?;
    }
    output.write_all(b"\n")?;
    let bad_quality = offset.wrapping_add(2);
    output.write_all(&vec![bad_quality; trimming.left])?;
    let quality: Vec<_> = read
        .get_quality_string()
        .iter()
        .map(|&quality| quality.wrapping_add(offset))
        .collect();
    output.write_all(&quality)?;
    output.write_all(&vec![bad_quality; trimming.right])?;
    output.write_all(b"\n")
}

pub fn correct_read_file(
    data: &KmerData,
    config: &HammerConfig,
    filename: &Path,
    good: &mut dyn Write,
    bad: &mut dyn Write,
) -> io::Result<CorrectionStats> {
    let size = read_buffer_size(config)?;
    let mut reads = Vec::new();
    let mut trims = Vec::new();
    let mut results = Vec::new();
    let mut input = HammerReadStream::new(filename, config)?;
    let mut stats = CorrectionStats::default();
    loop {
        reads.clear();
        trims.clear();
        while reads.len() < size {
            let Some(read) = input.read_next()? else {
                break;
            };
            let (read, trimming) = trim_read(read, config.input_trim_quality)?;
            reads.push(read);
            trims.push(trimming);
        }
        if reads.is_empty() {
            return Ok(stats);
        }
        results.resize(reads.len(), false);
        stats += correct_reads_batch(&mut results, &mut reads, data, config)?;
        for ((read, &trim), &kept) in reads.iter().zip(&trims).zip(&results) {
            let offset = config.input_qvoffset as u8;
            if kept {
                write_fastq(good, read, trim, offset)?;
            } else {
                write_fastq(bad, read, trim, offset)?;
            }
        }
    }
}

pub struct PairedCorrectionOutput<'a> {
    pub bad_left: &'a mut dyn Write,
    pub good_left: &'a mut dyn Write,
    pub bad_right: &'a mut dyn Write,
    pub good_right: &'a mut dyn Write,
    pub unpaired: &'a mut dyn Write,
}

pub fn correct_paired_read_files(
    data: &KmerData,
    config: &HammerConfig,
    left_filename: &Path,
    right_filename: &Path,
    output: &mut PairedCorrectionOutput<'_>,
) -> io::Result<CorrectionStats> {
    let size = read_buffer_size(config)?;
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut trims = Vec::new();
    let mut left_results = Vec::new();
    let mut right_results = Vec::new();
    let mut left_input = HammerReadStream::new(left_filename, config)?;
    let mut right_input = HammerReadStream::new(right_filename, config)?;
    let mut stats = CorrectionStats::default();
    let offset = config.input_qvoffset as u8;
    loop {
        left.clear();
        right.clear();
        trims.clear();
        while left.len() < size {
            match (left_input.read_next()?, right_input.read_next()?) {
                (Some(left_read), Some(right_read)) => {
                    let (left_read, left_trim) = trim_read(left_read, config.input_trim_quality)?;
                    let (right_read, right_trim) =
                        trim_read(right_read, config.input_trim_quality)?;
                    left.push(left_read);
                    right.push(right_read);
                    trims.push((left_trim, right_trim));
                }
                (None, None) => break,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Pair of read files {} and {} contain unequal amount of reads",
                            left_filename.display(),
                            right_filename.display()
                        ),
                    ));
                }
            }
        }
        if left.is_empty() {
            return Ok(stats);
        }
        left_results.resize(left.len(), false);
        right_results.resize(right.len(), false);
        stats += correct_reads_batch(&mut left_results, &mut left, data, config)?;
        stats += correct_reads_batch(&mut right_results, &mut right, data, config)?;
        for (i, &(left_trim, right_trim)) in trims.iter().enumerate() {
            if left_results[i] && right_results[i] {
                write_fastq(output.good_left, &left[i], left_trim, offset)?;
                write_fastq(output.good_right, &right[i], right_trim, offset)?;
            } else {
                let writer = if left_results[i] {
                    &mut *output.unpaired
                } else {
                    &mut *output.bad_left
                };
                write_fastq(writer, &left[i], left_trim, offset)?;
                let writer = if right_results[i] {
                    &mut *output.unpaired
                } else {
                    &mut *output.bad_right
                };
                write_fastq(writer, &right[i], right_trim, offset)?;
            }
        }
    }
}

pub fn get_largest_prefix(first: &OsStr, second: &OsStr) -> OsString {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::{OsStrExt, OsStringExt};
        let prefix: Vec<_> = first
            .as_bytes()
            .iter()
            .zip(second.as_bytes())
            .take_while(|(left, right)| left == right)
            .map(|(&left, _)| left)
            .collect();
        OsString::from_vec(prefix)
    }
    #[cfg(not(unix))]
    {
        let prefix: String = first
            .to_string_lossy()
            .chars()
            .zip(second.to_string_lossy().chars())
            .take_while(|(left, right)| left == right)
            .map(|(left, _)| left)
            .collect();
        OsString::from(prefix)
    }
}

fn make_writer(filename: &Path) -> io::Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create(filename)?))
}

pub fn correct_single_read_set(
    library: usize,
    read_set: usize,
    source: &Path,
    stats: &mut CorrectionStats,
    data: &KmerData,
    config: &HammerConfig,
    iteration: u32,
) -> io::Result<PathBuf> {
    let suffix = format!("{library}_{read_set}.cor.fastq");
    let corrected = get_reads_filename(&config.output_dir, source, iteration, &suffix);
    let mut good = make_writer(&corrected)?;
    let mut bad = make_writer(&get_reads_filename(
        &config.output_dir,
        source,
        iteration,
        "bad.fastq",
    ))?;
    *stats += correct_read_file(data, config, source, &mut good, &mut bad)?;
    good.flush()?;
    bad.flush()?;
    Ok(corrected)
}

pub fn correct_all_reads(
    data: &KmerData,
    config: &mut HammerConfig,
    iteration: u32,
) -> io::Result<usize> {
    let mut stats = CorrectionStats::default();
    let mut corrected_dataset = DataSet::default();
    for (library_index, library) in config.dataset.libraries().iter().enumerate() {
        let mut corrected_library = library.clone();
        corrected_library.clear();
        let mut read_set = 0;
        for (left, right) in library.paired_reads() {
            let suffix = format!("{library_index}_{read_set}.cor.fastq");
            let mut unpaired_source = get_largest_prefix(left.as_os_str(), right.as_os_str());
            unpaired_source.push("_unpaired.fastq");
            let corrected_left = get_reads_filename(&config.output_dir, left, iteration, &suffix);
            let corrected_right = get_reads_filename(&config.output_dir, right, iteration, &suffix);
            let corrected_unpaired = get_reads_filename(
                &config.output_dir,
                Path::new(&unpaired_source),
                iteration,
                &suffix,
            );

            let mut good_left = make_writer(&corrected_left)?;
            let mut bad_left = make_writer(&get_reads_filename(
                &config.output_dir,
                left,
                iteration,
                "bad.fastq",
            ))?;
            let mut good_right = make_writer(&corrected_right)?;
            let mut bad_right = make_writer(&get_reads_filename(
                &config.output_dir,
                right,
                iteration,
                "bad.fastq",
            ))?;
            let mut unpaired = make_writer(&corrected_unpaired)?;
            stats += correct_paired_read_files(
                data,
                config,
                left,
                right,
                &mut PairedCorrectionOutput {
                    bad_left: &mut bad_left,
                    good_left: &mut good_left,
                    bad_right: &mut bad_right,
                    good_right: &mut good_right,
                    unpaired: &mut unpaired,
                },
            )?;
            for writer in [
                &mut good_left,
                &mut bad_left,
                &mut good_right,
                &mut bad_right,
                &mut unpaired,
            ] {
                writer.flush()?;
            }
            corrected_library.push_back_paired(corrected_left, corrected_right);
            corrected_library.push_back_single(corrected_unpaired);
            read_set += 1;
        }
        for source in library.merged_reads() {
            corrected_library.push_back_merged(correct_single_read_set(
                library_index,
                read_set,
                source,
                &mut stats,
                data,
                config,
                iteration,
            )?);
            read_set += 1;
        }
        for source in library.single_reads() {
            corrected_library.push_back_single(correct_single_read_set(
                library_index,
                read_set,
                source,
                &mut stats,
                data,
                config,
                iteration,
            )?);
            read_set += 1;
        }
        corrected_dataset.push_back(corrected_library);
    }
    config.dataset = corrected_dataset;
    eprintln!(
        "Correction done. Changed {} bases in {} reads.",
        stats.changed_nucleotides, stats.changed_reads
    );
    eprintln!(
        "Failed to correct {} bases out of {}.",
        stats.uncorrected_nucleotides, stats.total_nucleotides
    );
    Ok(stats.changed_reads)
}
