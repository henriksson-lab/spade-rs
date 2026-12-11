// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::thread;

use crate::common::configs::launch_info::init_libs;
use crate::common::io::{
    dataset_support::dataset_readers::single_easy_reader,
    reads::{file_read_flags::FileReadFlags, io_helper::SingleStreams},
};
use crate::common::library::{library::DataSet, library_data::LibraryData};
use crate::common::pipeline::sequence_mapper_gp_api::mapper_instance;
use crate::common::sequence::rtseq::RtSeq;
use crate::projects::spades_tools::{invalid_option, option_number, option_value};

use super::{load_mapping_graph_pack, profile_storage::EdgeProfileStorage};

pub const USAGE: &str = "Usage: unitig-coverage <dataset.yaml> <graph.gfa|graph-pack-prefix> <output.tsv> [-k KMER] [-t THREADS] [--tmpdir DIR]";

pub struct GraphConfig {
    pub k: u32,
    pub dataset: PathBuf,
    pub graph: PathBuf,
    pub tmpdir: PathBuf,
    pub outfile: PathBuf,
    pub nthreads: usize,
}

pub fn process_cmdline(
    mut args: impl Iterator<Item = OsString>,
) -> io::Result<Option<GraphConfig>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut k = 21;
    let mut nthreads = available / 2 + 1;
    let mut tmpdir = PathBuf::from("tmp");
    let mut positional = Vec::new();
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE as u32)?,
            Some("-t" | "--threads") => {
                nthreads = option_number(&mut args, "--threads", 1_usize..)?.min(available)
            }
            Some("--tmpdir") => tmpdir = option_value(&mut args, "--tmpdir")?.into(),
            Some("-h" | "--help") => return Ok(None),
            Some("--") => {
                positional.extend(args.map(PathBuf::from));
                break;
            }
            Some(option) if option.starts_with('-') && option != "-" => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ => positional.push(option.into()),
        }
    }
    let [dataset, graph, outfile] = positional
        .try_into()
        .map_err(|_| invalid_option("expected a dataset, graph, and output path"))?;
    Ok(Some(GraphConfig {
        k,
        dataset,
        graph,
        tmpdir,
        outfile,
        nthreads,
    }))
}

pub fn run(config: GraphConfig) -> io::Result<()> {
    create_dir_all(&config.tmpdir)?;
    let mut dataset = DataSet::<LibraryData>::from_path(config.dataset)?;
    let sample_count = dataset.lib_count();
    if sample_count == 0 {
        return Err(invalid_option("expected at least one sequencing library"));
    }
    let (pack, labels) = load_mapping_graph_pack(
        config.k,
        &config.graph,
        &config.tmpdir,
        sample_count,
        config.nthreads,
    )?;
    init_libs(&mut dataset, config.nthreads, &config.tmpdir)?;
    let mut streams = SingleStreams::default();
    for lib in dataset.libraries() {
        streams.push_back(single_easy_reader(
            lib,
            true,
            true,
            true,
            FileReadFlags::default(),
        )?);
    }
    let storage = EdgeProfileStorage::new(sample_count);
    storage.fill_with_threads(
        &pack.graph,
        &mut streams,
        &mapper_instance(&pack),
        config.nthreads,
    )?;
    streams.close()?;
    let mut output = BufWriter::new(File::create(config.outfile)?);
    storage.save(&pack.graph, &mut output, labels.edge_naming_f())?;
    output.flush()
}
