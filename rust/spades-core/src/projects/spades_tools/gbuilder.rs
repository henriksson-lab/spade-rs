// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::assembly_graph::construction::debruijn_graph_constructor::{
    FastGraphFromSequencesConstructor, UnbranchingPathExtractor,
};
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::graph_support::coverage_filling::fill_coverage_and_flanking_from_phm;
use crate::common::assembly_graph::graph_support::detail_coverage::FlankingCoverage;
use crate::common::configs::launch_info::init_libs;
use crate::common::io::binary::basic::BasicGraphIo;
use crate::common::io::binary::io_base::IoBase;
use crate::common::io::dataset_support::read_converter::{
    ReadConverter, single_binary_readers_for_libs,
};
use crate::common::io::graph::fastg_writer::FastgWriter;
use crate::common::io::graph::gfa_writer::GfaWriter;
use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::header_naming::make_contig_id_with_length;
use crate::common::io::reads::osequencestream::FastaWriter;
use crate::common::kmer_index::extension_index::kmer_extension_index_builder::DeBruijnExtensionIndexBuilder;
use crate::common::kmer_index::ph_map::coverage_hash_map_builder::{
    CoverageHashMapBuilder, CoverageMap,
};
use crate::common::library::library::{DataSet, SequencingLibrary};
use crate::common::library::library_data::LibraryData;
use crate::common::library::library_fwd::{LibraryOrientation, LibraryType};
use crate::common::utils::filesystem::temporary::make_temp_dir;
use crate::include::k_range::{MAX_K, MIN_K};

use super::{invalid_option, option_number, option_value};

pub const USAGE: &str = "Usage: spades-gbuilder <dataset.yaml|reads.fasta> <output> [options]
Construct a de Bruijn graph from reads or contigs.
  -k KMER            Odd k-mer length (default: 21)
  -c                 Infer graph coverage
  -t COUNT           Worker threads (default: half the available threads plus one)
  -tmp-dir PATH      Scratch directory (default: tmp)
  -b BYTES           Sorting buffer size per thread (default: 536870912)
  --unitigs          Write unitigs as FASTA (default)
  --fastg            Write graph as FASTG
  --gfa              Write graph as GFA
  --spades           Save the native SPAdes graph and coverage files";

const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum OutputType {
    Unitigs,
    Fastg,
    Gfa,
    Spades,
}

pub struct GraphConfig {
    pub k: usize,
    pub file: PathBuf,
    pub tmpdir: PathBuf,
    pub outfile: PathBuf,
    pub nthreads: usize,
    pub buff_size: usize,
    pub mode: OutputType,
    pub coverage: bool,
}

fn set_mode(mode: &mut Option<OutputType>, value: OutputType) -> io::Result<()> {
    if mode.replace(value).is_some() {
        return Err(invalid_option("only one output format can be selected"));
    }
    Ok(())
}

pub fn process_cmdline(
    mut args: impl Iterator<Item = OsString>,
) -> io::Result<Option<GraphConfig>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut k = 21;
    let mut coverage = false;
    let mut nthreads = available / 2 + 1;
    let mut tmpdir = PathBuf::from("tmp");
    let mut buff_size = 512 << 20;
    let mut mode = None;
    let mut positional = Vec::new();
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = option_number(&mut args, "-k", MIN_K..MAX_K)?,
            Some("-c") => coverage = true,
            Some("-t") => nthreads = option_number(&mut args, "-t", 1_usize..)?.min(available),
            Some("-tmp-dir") => tmpdir = option_value(&mut args, "-tmp-dir")?.into(),
            Some("-b") => buff_size = option_number(&mut args, "-b", ..)?,
            Some("--unitigs") => set_mode(&mut mode, OutputType::Unitigs)?,
            Some("--fastg") => set_mode(&mut mode, OutputType::Fastg)?,
            Some("--gfa") => set_mode(&mut mode, OutputType::Gfa)?,
            Some("--spades") => set_mode(&mut mode, OutputType::Spades)?,
            Some("-h" | "--help") => return Ok(None),
            Some("--") => {
                positional.extend(args.map(PathBuf::from));
                break;
            }
            Some(option) if option.starts_with('-') && option != "-" => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ => positional.push(PathBuf::from(option)),
        }
    }
    let [file, outfile] = positional
        .try_into()
        .map_err(|_| invalid_option("expected a dataset or reads file and an output path"))?;
    if k % 2 == 0 {
        return Err(invalid_option("k-mer size must be odd"));
    }
    Ok(Some(GraphConfig {
        k,
        file,
        tmpdir,
        outfile,
        nthreads,
        buff_size,
        mode: mode.unwrap_or(OutputType::Unitigs),
        coverage,
    }))
}

fn load_dataset(filename: &Path) -> io::Result<DataSet<LibraryData>> {
    if filename.extension().is_some_and(|ext| ext == "yaml") {
        return DataSet::from_path(filename);
    }
    if !filename.try_exists()? {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("input file {} does not exist", filename.display()),
        ));
    }
    let mut input = SequencingLibrary::<LibraryData>::default();
    input.push_back_single(filename);
    input.set_orientation(LibraryOrientation::Undefined);
    input.set_type(LibraryType::SingleReads);
    let mut dataset = DataSet::default();
    dataset.push_back(input);
    Ok(dataset)
}

pub fn run(config: GraphConfig) -> io::Result<()> {
    if !(MIN_K..MAX_K).contains(&config.k) || config.k % 2 == 0 || config.nthreads == 0 {
        return Err(invalid_option(
            "k-mer length or worker count is out of range",
        ));
    }
    let mut dataset = load_dataset(&config.file)?;
    create_dir_all(&config.tmpdir)?;
    let workdir = make_temp_dir(&config.tmpdir, "construction")?;
    init_libs(&mut dataset, config.nthreads, &config.tmpdir)?;

    let mut libs_for_construction = Vec::new();
    for (i, lib) in dataset.libraries_mut().iter_mut().enumerate() {
        if lib.is_graph_constructable() {
            libs_for_construction.push(i);
            ReadConverter::convert_to_binary(lib, FileReadFlags::empty(), None)?;
        }
    }
    let mut streams =
        single_binary_readers_for_libs(&dataset, &libs_for_construction, true, true, 0)?;
    let (extension_index, kmers) = DeBruijnExtensionIndexBuilder
        .build_extension_index_from_stream(workdir, config.k, &mut streams, config.buff_size)?;
    let edge_sequences = UnbranchingPathExtractor::new(&extension_index, config.k)
        .extract_unbranching_paths_and_loops(16 * config.nthreads)?;

    if config.mode == OutputType::Unitigs {
        streams.close()?;
        let mut output = BufWriter::new(File::create(&config.outfile)?);
        for (i, edge) in edge_sequences.iter().enumerate() {
            let name = make_contig_id_with_length(i + 1, edge.size(), "EDGE");
            FastaWriter::write_named(&mut output, name.as_bytes(), edge.str().as_bytes())?;
        }
        return output.flush();
    }

    let mut graph = Graph::new(config.k as u32);
    FastGraphFromSequencesConstructor::new(config.k, &extension_index)
        .construct_graph(&mut graph, &edge_sequences);
    if config.coverage {
        let mut coverage_map = CoverageMap::new((config.k + 1) as u32);
        CoverageHashMapBuilder.build_index(&mut coverage_map, &kmers, &mut streams)?;
        fill_coverage_and_flanking_from_phm(
            &coverage_map,
            &mut graph,
            &FlankingCoverage::new(50),
            config.nthreads,
        );
    }
    streams.close()?;

    match config.mode {
        OutputType::Unitigs => unreachable!(),
        OutputType::Fastg => FastgWriter::new(&graph, &config.outfile).write_segments_and_links(),
        OutputType::Gfa => {
            let mut output = BufWriter::new(File::create(&config.outfile)?);
            GfaWriter::new(&graph, &mut output)
                .write_segments_and_links("SPAdes", PACKAGE_VERSION.trim())?;
            output.flush()
        }
        OutputType::Spades => BasicGraphIo::default().save(&config.outfile, &graph),
    }
}
