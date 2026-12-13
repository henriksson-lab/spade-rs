// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    fs::File,
    io::{self, BufReader, BufWriter, Write},
    path::Path,
};

use crate::common::adt::concurrent_dsu::ConcurrentDsu;
use crate::common::io::reads::{
    file_read_flags::{FileReadFlags, OffsetType},
    file_reader::FileReadStream,
    read_stream::ReadStreamSource,
    single_read::SingleRead,
};

use super::{
    config_struct_hammer::HammerConfig,
    expander::Expander,
    globals::QualityProbabilities,
    hamcluster::{KmerHamClusterer, TauOneKmerHamClusterer},
    hammer_tools::{
        correct_all_reads, get_filename, get_iteration_filename, get_numbered_iteration_filename,
    },
    kmer_cluster::KmerClustering,
    kmer_data::{KmerData, KmerDataCounter},
};

pub fn determine_offset(path: &Path) -> io::Result<i32> {
    let flags = FileReadFlags::new(OffsetType::UnknownOffset, true, false, true, false);
    let mut stream = FileReadStream::new(path, flags)?;
    for _ in 0..10_000 {
        if stream.eof() {
            break;
        }
        let mut read = SingleRead::default();
        stream.read(&mut read)?;
        for &quality in read.get_quality_string() {
            if (quality as i8) < b';' as i8 {
                return Ok(33);
            }
            if quality > b'K' {
                return Ok(64);
            }
        }
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        "Failed to determine PHRED offset. Specify it manually and restart.",
    ))
}

fn save_kmer_index(data: &KmerData, path: &Path) -> io::Result<()> {
    eprintln!("Debug mode on. Dumping K-mer index");
    let mut output = BufWriter::new(File::create(path)?);
    data.binary_write(&mut output)?;
    output.flush()
}

fn load_kmer_index(data: &mut KmerData, path: &Path) -> io::Result<()> {
    eprintln!("Reading K-mer index");
    data.binary_read(&mut BufReader::new(File::open(path)?), path)
}

fn write_solid_kmers(data: &KmerData, path: &Path) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for index in 0..data.size() {
        let stat = &data[index];
        if stat.good() {
            writeln!(
                output,
                "{}\n>{index}  cnt={}  tql={}",
                data.kmer(index),
                stat.count(),
                1.0 - stat.total_qual
            )?;
        }
    }
    output.flush()
}

/// Runs BayesHammer and writes the corrected dataset description.
pub fn run(config: &mut HammerConfig) -> io::Result<()> {
    eprintln!(
        "Maximum # of threads to use: {}",
        config.general_max_nthreads
    );

    config.input_qvoffset = match config.input_qvoffset_opt {
        Some(offset) => offset,
        None => {
            eprintln!("Trying to determine PHRED offset");
            let path = config.dataset.reads().next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "Hammer dataset has no reads")
            })?;
            let offset = determine_offset(path)?;
            eprintln!("Determined value is {offset}");
            offset
        }
    };
    let probabilities = QualityProbabilities::new();
    let tau = u32::try_from(config.general_tau)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))?;

    for iteration in 0..config.general_max_iterations {
        eprintln!("\n     === ITERATION {iteration} begins ===");
        let do_everything = config.general_do_everything_after_first_iteration && iteration > 0;
        let mut data = KmerData::new();
        let working_dir = &config.input_working_dir;
        let kmer_index = get_iteration_filename(working_dir, iteration, "kmer.index");
        let hamming_classes = get_iteration_filename(working_dir, iteration, "kmers.hamming");
        let counter = KmerDataCounter::new(config.count_numfiles as usize);
        if config.count_do || do_everything {
            counter.build_kmer_index(&mut data, config)?;
            if config.general_debug {
                save_kmer_index(&data, &kmer_index)?;
            }
        } else {
            load_kmer_index(&mut data, &kmer_index)?;
        }

        if config.hamming_do || do_everything {
            let mut disjoint_sets = ConcurrentDsu::new(data.size());
            let hamming_prefix = get_iteration_filename(working_dir, iteration, "kmers.hamcls");
            eprintln!("Clustering Hamming graph.");
            if tau > 1 {
                KmerHamClusterer::new(tau).cluster(
                    &hamming_prefix,
                    &data,
                    &disjoint_sets,
                    config,
                )?;
            } else {
                TauOneKmerHamClusterer::new().cluster(
                    &hamming_prefix,
                    &data,
                    &disjoint_sets,
                    config,
                )?;
            }
            eprintln!("Extracting clusters:");
            let classes = disjoint_sets.extract_to_file(&hamming_classes)?;
            eprintln!("Clustering done. Total clusters: {classes}");
        }

        let kmer_index = get_iteration_filename(working_dir, iteration, "kmer.index2");
        if config.bayes_do || do_everything {
            counter.fill_kmer_data(&mut data, config)?;
            eprintln!("Subclustering Hamming graph");
            KmerClustering::new(&mut data, config, &probabilities).process(&hamming_classes)?;
            eprintln!("Finished clustering.");
            if config.general_debug {
                save_kmer_index(&data, &kmer_index)?;
            }
        } else {
            load_kmer_index(&mut data, &kmer_index)?;
        }

        let kmer_index = get_iteration_filename(working_dir, iteration, "kmer.index3");
        if config.expand_do || do_everything {
            let threads = config.general_max_nthreads.min(config.expand_nthreads);
            eprintln!("Starting solid k-mers expansion in {threads} threads.");
            for expansion in 0..config.expand_max_iterations {
                let changed = Expander::expand(&mut data, config, &probabilities)?;
                if config.expand_write_each_iteration {
                    let path = get_numbered_iteration_filename(
                        working_dir,
                        iteration as i32,
                        "goodkmers",
                        expansion as i32,
                    );
                    write_solid_kmers(&data, &path)?;
                }
                eprintln!("Solid k-mers iteration {expansion} produced {changed} new k-mers.");
                if changed < 10 {
                    break;
                }
            }
            eprintln!("Solid k-mers finalized");
            if config.general_debug {
                save_kmer_index(&data, &kmer_index)?;
            }
        } else {
            load_kmer_index(&mut data, &kmer_index)?;
        }

        let changed_reads = if config.correct_do || do_everything {
            correct_all_reads(&data, config, iteration)?
        } else {
            0
        };
        if changed_reads < 1 {
            eprintln!("Too few reads have changed in this iteration. Exiting.");
            break;
        }
    }

    let path = get_filename(&config.output_dir, "corrected.yaml");
    eprintln!("Saving corrected dataset description to {}", path.display());
    config.dataset.save(path)?;
    eprintln!("All done. Exiting.");
    Ok(())
}
