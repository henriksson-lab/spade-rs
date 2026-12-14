// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::alignment::{
    bwa_index::{AlignmentMode, GraphAligner, RetainAlignments},
    bwa_sequence_mapper::BwaReadMapper,
    long_read_mapper::LongReadMapper,
    long_read_storage::PathStorage,
    sequence_mapper_notifier::{MapLibFunc, SequenceMapperNotifier},
};
use crate::common::assembly_graph::{
    core::graph::Graph,
    paths::{
        bidirectional_path::GappedPathStorage,
        bidirectional_path_io::bidirectional_path_output::{GfaPathWriter, Version},
    },
};
use crate::common::configs::{aligner_config::PacbioProcessor, launch_info::init_libs};
use crate::common::io::{
    binary::io_base::load,
    dataset_support::{
        dataset_readers::single_easy_readers,
        read_converter::{ReadConverter, SequencingLibraryT},
    },
    graph::gfa_reader::GfaReader,
    reads::file_read_flags::FileReadFlags,
    utils::{edge_namer::map_naming_f, id_mapper::IdMapper},
};
use crate::common::library::{library::DataSet, library_data::LibraryData};
use crate::common::paired_info::{
    index_point::{DeWeight, IndexPoint},
    paired_info::UnclusteredPairedInfoIndex,
    paired_info_utils::fill_paired_index,
};
use crate::projects::spades::{
    hybrid_aligning::pacbio_align_library_with_aligner, hybrid_gap_closer::GapStorage,
};

use super::{invalid_option, option_number, option_value};

pub const USAGE: &str = "Usage: spades-gmapper DATASET GRAPH OUTPUT [OPTIONS]
Map sequencing reads or contigs to a de Bruijn graph.
  DATASET            Dataset description in YAML
  GRAPH              GFA graph, or binary graph basename with -k
  OUTPUT             Output filename
  -l INDEX           Library index, zero-based (default: 0)
  -k KMER            K-mer length for a binary graph
  -t THREADS         Number of worker threads
  --tmp-dir DIR      Scratch directory (default: tmp)
  --bin-load         Reuse binary reads in the scratch directory
  --hic              Aggregate paired links in Hi-C mode
  --graph-aligner minibwa|bwa
                     Graph aligner backend (bwa requires legacy-bwa)
  -Xillumina | -Xpacbio | -Xintractg | -Xhic
                     Alignment mode for contigs and short reads
  -Rdefault | -Rall | -Rprimary | -Rquality
                     Graph alignments to retain
  -h, --help         Show help";

const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

pub struct Args {
    pub k: Option<u32>,
    pub file: PathBuf,
    pub graph: PathBuf,
    pub tmpdir: PathBuf,
    pub outfile: PathBuf,
    pub nthreads: usize,
    pub libindex: usize,
    pub mode: AlignmentMode,
    pub graph_aligner: GraphAligner,
    pub retain: RetainAlignments,
    pub hic: bool,
    pub bin_load: bool,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut result = Args {
        k: None,
        file: PathBuf::new(),
        graph: PathBuf::new(),
        tmpdir: PathBuf::from("tmp"),
        outfile: PathBuf::new(),
        nthreads: available / 2 + 1,
        libindex: 0,
        mode: AlignmentMode::Default,
        graph_aligner: GraphAligner::default(),
        retain: RetainAlignments::Default,
        hic: false,
        bin_load: false,
    };

    let mut positional = Vec::new();
    let mut end_of_options = false;
    while let Some(option) = args.next() {
        if end_of_options {
            positional.push(option);
            continue;
        }
        match option.to_str() {
            Some("-h" | "--help") => return Ok(None),
            Some("--") => end_of_options = true,
            Some("-l") => result.libindex = option_number(&mut args, "-l", ..)?,
            Some("-k") => result.k = Some(option_number(&mut args, "-k", ..)?),
            Some("-t") => {
                result.nthreads = option_number(&mut args, "-t", 1_usize..)?.min(available)
            }
            Some("--tmp-dir") => result.tmpdir = option_value(&mut args, "--tmp-dir")?.into(),
            Some("--bin-load") => result.bin_load = true,
            Some("--hic") => result.hic = true,
            Some("--graph-aligner") => {
                let value = option_value(&mut args, "--graph-aligner")?;
                result.graph_aligner = value
                    .to_str()
                    .ok_or_else(|| invalid_option("graph aligner must be UTF-8"))?
                    .parse()?;
            }
            Some("-Xillumina") => result.mode = AlignmentMode::Illumina,
            Some("-Xpacbio") => result.mode = AlignmentMode::PacBio,
            Some("-Xintractg") => result.mode = AlignmentMode::IntraCtg,
            Some("-Xhic") => result.mode = AlignmentMode::HiC,
            Some("-Rdefault") => result.retain = RetainAlignments::Default,
            Some("-Rall") => result.retain = RetainAlignments::All,
            Some("-Rprimary") => result.retain = RetainAlignments::OnlyPrimary,
            Some("-Rquality") => result.retain = RetainAlignments::QualityPrimary,
            Some(arg) if arg.starts_with('-') && arg != "-" => {
                return Err(invalid_option(format!("unknown option {arg}")));
            }
            _ => positional.push(option),
        }
    }

    let [dataset, graph, output]: [OsString; 3] = positional
        .try_into()
        .map_err(|_| invalid_option("expected dataset, graph, and output filenames"))?;
    result.file = dataset.into();
    result.graph = graph.into();
    result.outfile = if output.is_empty() {
        PathBuf::from("-")
    } else {
        output.into()
    };
    if result.hic {
        if result.mode == AlignmentMode::Default {
            result.mode = AlignmentMode::HiC;
        }
        if result.retain == RetainAlignments::Default {
            result.retain = RetainAlignments::QualityPrimary;
        }
    }
    Ok(Some(result))
}

fn process_contigs(
    graph: &Graph,
    mode: AlignmentMode,
    retain: RetainAlignments,
    graph_aligner: GraphAligner,
    library: &SequencingLibraryT,
    paths: &mut PathStorage,
    trusted_paths: &mut GappedPathStorage,
    threads: usize,
) -> io::Result<()> {
    let mut notifier = SequenceMapperNotifier::new(1);
    let listener = LongReadMapper::new(graph, paths, trusted_paths, library.library_type());
    notifier.subscribe(&listener, 0)?;

    eprintln!("Mapping graph using {}", graph_aligner.as_str());
    let mapper = BwaReadMapper::with_aligner(graph, mode, retain, graph_aligner)?;
    let mut streams = single_easy_readers(library, false, false, false, FileReadFlags::default())?;
    notifier.process_library(&mut streams, &mapper, threads)
}

fn load_graph(path: &Path, k: Option<u32>) -> io::Result<(Graph, IdMapper<String>)> {
    let mut graph = Graph::new(k.unwrap_or(u32::MAX));
    let mut names = IdMapper::default();
    let mut detected_k = u32::MAX;

    eprintln!("Loading de Bruijn graph from {}", path.display());
    if path.extension().is_some_and(|ext| ext == "gfa") {
        let mut reader = GfaReader::new(path);
        detected_k = reader.to_graph(&mut graph, Some(&mut names))?;
        eprintln!(
            "GFA segments: {}, links: {}, paths: {}",
            reader.num_edges(),
            reader.num_links(),
            reader.num_paths()
        );
    } else {
        if k.is_none() {
            return Err(invalid_option(
                "k-mer length should be specified for a binary graph",
            ));
        }
        if !load(path, &mut graph)? {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty binary graph",
            ));
        }
        for edge in graph.edges() {
            let id = edge.int_id() as usize;
            names.map(id.to_string(), id);
        }
    }

    if detected_k == u32::MAX {
        eprintln!("Graph seems to be multiplexed");
    } else {
        eprintln!("Detected k: {detected_k}");
        if detected_k != 0 && detected_k.is_multiple_of(2) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "k-mer length must be odd",
            ));
        }
        if graph.k() != detected_k {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "inconsistent k-mer length after GFA import",
            ));
        }
    }
    eprintln!(
        "Graph loaded. Total vertices: {}, total edges: {}",
        graph.size(),
        graph.e_size()
    );
    Ok((graph, names))
}

fn write_mapped_paths(
    output: &mut impl Write,
    graph: &Graph,
    names: &IdMapper<String>,
    storage: &PathStorage,
) -> io::Result<()> {
    let mut writer =
        GfaPathWriter::with_naming(graph, output, map_naming_f(names, None), Version::GfaV12);
    writer.write_segments_and_links("SPAdes", PACKAGE_VERSION.trim())?;
    let mut paths = Vec::new();
    storage.save_all_paths(&mut paths);
    for (index, entry) in paths.iter().enumerate() {
        let path = entry.path();
        let weight = entry.weight();
        writer.write_paths(
            path,
            &format!("PATH_{}_length_{}_weigth_{weight}", index + 1, path.len()),
            &format!("Z:W:{weight}"),
        )?;
    }
    Ok(())
}

fn write_paired_links(
    output: &mut impl Write,
    graph: &Graph,
    names: &IdMapper<String>,
    index: &UnclusteredPairedInfoIndex,
    hic: bool,
) -> io::Result<()> {
    for first in graph.edges() {
        let first_name = &names[first.int_id() as usize];
        for (second, histogram) in index.get_half(graph, first) {
            let second_name = &names[second.int_id() as usize];
            if hic {
                if histogram.size() != 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "expected one distance for a Hi-C link",
                    ));
                }
                let reverse = graph.conjugate_edge(second);
                if second > reverse {
                    continue;
                }

                let mut weight = DeWeight::default();
                let mut add_weight = |source, target| {
                    if let Some(point) = index.get(graph, source, target).iter().next() {
                        weight += f64::from(point.weight());
                    }
                };
                if second != first {
                    add_weight(first, second);
                    add_weight(first, reverse);
                    add_weight(second, first);
                    add_weight(reverse, first);
                } else {
                    add_weight(first, first);
                    add_weight(reverse, first);
                    add_weight(first, reverse);
                }

                writeln!(
                    output,
                    "{first_name}\t{first}\t{second_name}\t{second}\t{weight}"
                )?;
            } else {
                for point in histogram {
                    writeln!(output, "{first_name}\t{second_name}\t{point}")?;
                }
            }
        }
    }
    Ok(())
}

pub fn run(args: Args) -> io::Result<()> {
    args.graph_aligner.ensure_available()?;
    eprintln!("SPAdes sequence-to-graph mapper");
    eprintln!("Maximum # of threads to use: {}", args.nthreads);
    create_dir_all(&args.tmpdir)?;
    let mut dataset = DataSet::<LibraryData>::from_path(&args.file)?;
    if args.libindex >= dataset.lib_count() {
        return Err(invalid_option("invalid library index"));
    }

    let (graph, names) = load_graph(&args.graph, args.k)?;
    init_libs(&mut dataset, args.nthreads, &args.tmpdir)?;
    let library = &mut dataset.libraries_mut()[args.libindex];

    if library.is_contig_lib() || library.is_long_read_lib() || library.is_single() {
        let mut path_storage = PathStorage::default();
        if library.is_contig_lib() || library.is_single() {
            eprintln!("Mapping sequencing library #{}", args.libindex);
            let mut trusted_paths = GappedPathStorage::default();
            process_contigs(
                &graph,
                args.mode,
                args.retain,
                args.graph_aligner,
                library,
                &mut path_storage,
                &mut trusted_paths,
                args.nthreads,
            )?;
        } else {
            let mut gap_storage = GapStorage::new();
            pacbio_align_library_with_aligner(
                &graph,
                library,
                &mut path_storage,
                &mut gap_storage,
                args.nthreads,
                PacbioProcessor::default(),
                args.graph_aligner,
            )?;
        }

        eprintln!("Saving to {}", args.outfile.display());
        let mut output = BufWriter::new(File::create(args.outfile)?);
        write_mapped_paths(&mut output, &graph, &names, &path_storage)?;
        output.flush()?;
    } else if library.is_paired() {
        let mut index = UnclusteredPairedInfoIndex::new();
        let mapper =
            BwaReadMapper::with_aligner(&graph, args.mode, args.retain, args.graph_aligner)?;
        if !args.bin_load || !ReadConverter::load_lib_if_exists(library)? {
            ReadConverter::convert_to_binary_with_threads(
                library,
                FileReadFlags::default(),
                None,
                args.nthreads,
            )?;
        }
        fill_paired_index(
            &graph,
            &MapLibFunc,
            &mapper,
            library,
            &mut index,
            None,
            0,
            u32::MAX,
            true,
            args.nthreads,
        )?;

        eprintln!("Saving to {}", args.outfile.display());
        let mut output = BufWriter::new(File::create(args.outfile)?);
        write_paired_links(&mut output, &graph, &names, &index, args.hic)?;
        output.flush()?;
    }
    Ok(())
}
