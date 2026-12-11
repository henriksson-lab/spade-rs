// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeSet,
    ffi::OsString,
    fs::{self, File},
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
    thread,
    time::Instant,
};

use crate::{
    common::{
        assembly_graph::{
            core::graph::{EdgeId, Graph},
            paths::{
                bidirectional_path_container::PathContainer,
                bidirectional_path_io::{
                    bidirectional_path_output::{ContigWriter, GfaPathWriter, Version},
                    io_support::DefaultContigNameGenerator,
                },
            },
        },
        auxiliary_graphs::{
            contracted_graph::contracted_graph_builder::DbgContractedGraphFactory,
            scaffold_graph::{scaffold_graph::ScaffoldEdge, scaffold_vertex::ScaffoldVertex},
        },
        barcode_index::{
            barcode_index::FrameBarcodeIndex,
            barcode_info_extractor::FrameBarcodeIndexInfoExtractor,
        },
        configs::launch_info::init_libs,
        io::{
            graph::gfa_reader::GfaReader,
            utils::{edge_namer::map_naming_f, id_mapper::IdMapper},
        },
        library::{library::DataSet, library_data::LibraryData, library_fwd::LibraryType},
        math::xmath,
    },
    projects::spades_tools::{invalid_option, option_number, option_value},
};

use super::{
    PACKAGE_VERSION,
    barcode_index_construction::{construct_barcode_index, downsample_barcode_index},
    graph_resolver::GraphResolver,
    graph_resolver_io::TransformedGraphIo,
    path_extractor::PathExtractor,
    scaffold_graph_helper::LinkIndexGraphConstructor,
    vertex_resolver::{LinkMap, VertexResolver, VertexResults},
};

pub const USAGE: &str = "\
Usage: splitter <graph.gfa> <read-clouds.yaml> <output> [options]
  -l INDEX                    Library index (default 0)
  -t THREADS                  Maximum worker threads
  --sampling-factor FRACTION  Fraction of barcodes to retain
  --seed NUMBER               Downsampling seed
  --assembly-info PATH        metaFlye assembly_info.txt for meta mode
  -Gmdbg | -Gblunt             Assembly graph type
  -Mdiploid | -Mmeta           Repeat resolution mode
  --score NUM                 Minimum count of shared barcodes
  --rel-threshold NUM         Relative score threshold
  --scaffold-links            Use scaffold links
  --length-threshold LENGTH   Minimum scaffold graph edge length in meta mode
  --mapping-k K               K-mer length for mapping reads
  --frame-size SIZE           Size of one barcode index frame
  --linkage-distance LENGTH   Same-fragment distance for reads
  --tail-threshold LENGTH     Barcode distance from an edge endpoint
  --count-threshold COUNT     Minimum reads for each barcode
  --bin-load                  Load cached barcode index
  --debug                     Preserve barcode index
  --tmp-dir DIR               Scratch directory (default saves)
  --ref FASTA                 Reference path for evaluation";

#[derive(Clone, Copy)]
enum GraphType {
    Blunted,
    Multiplexed,
}

#[derive(Clone, Copy, Eq, PartialEq)]
enum ResolutionMode {
    Diploid,
    Meta,
}

pub struct Config {
    k: u32,
    mapping_k: u32,
    graph: PathBuf,
    output_dir: PathBuf,
    refpath: Option<PathBuf>,
    assembly_info: Option<PathBuf>,
    nthreads: usize,
    dataset: PathBuf,
    tmpdir: PathBuf,
    libindex: usize,
    graph_type: GraphType,
    mode: ResolutionMode,
    bin_load: bool,
    debug: bool,
    frame_size: usize,
    read_linkage_distance: usize,
    sampling_factor: f64,
    seed: i32,
    graph_score_threshold: f64,
    tail_threshold: usize,
    count_threshold: usize,
    rel_threshold: f64,
    scaffold_links: bool,
    length_threshold: usize,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            k: 55,
            mapping_k: 31,
            graph: PathBuf::new(),
            output_dir: PathBuf::new(),
            refpath: None,
            assembly_info: None,
            nthreads: available_threads() / 2 + 1,
            dataset: PathBuf::new(),
            tmpdir: PathBuf::from("saves"),
            libindex: 0,
            graph_type: GraphType::Multiplexed,
            mode: ResolutionMode::Diploid,
            bin_load: false,
            debug: false,
            frame_size: 40_000,
            read_linkage_distance: 40_000,
            sampling_factor: 1.0,
            seed: 999,
            graph_score_threshold: 2.0,
            tail_threshold: 200_000,
            count_threshold: 1,
            rel_threshold: 2.0,
            scaffold_links: false,
            length_threshold: 2000,
        }
    }
}

fn available_threads() -> usize {
    thread::available_parallelism().map_or(1, usize::from)
}

pub fn process_cmdline(args: impl IntoIterator<Item = OsString>) -> io::Result<Option<Config>> {
    let mut args = args.into_iter();
    let mut cfg = Config::default();
    let mut positional = Vec::new();
    while let Some(arg) = args.next() {
        let name = arg.to_str().unwrap_or_default();
        match name {
            "-h" | "--help" => return Ok(None),
            "-l" => cfg.libindex = option_number(&mut args, name, ..)?,
            "-t" => cfg.nthreads = option_number(&mut args, name, 1..)?,
            "--sampling-factor" => cfg.sampling_factor = option_number(&mut args, name, 0.0..=1.0)?,
            "--seed" => cfg.seed = option_number(&mut args, name, ..)?,
            "--assembly-info" => cfg.assembly_info = Some(option_value(&mut args, name)?.into()),
            "-Gmdbg" => cfg.graph_type = GraphType::Multiplexed,
            "-Gblunt" => cfg.graph_type = GraphType::Blunted,
            "-Mdiploid" => cfg.mode = ResolutionMode::Diploid,
            "-Mmeta" => cfg.mode = ResolutionMode::Meta,
            "--score" => cfg.graph_score_threshold = option_number(&mut args, name, ..)?,
            "--rel-threshold" => cfg.rel_threshold = option_number(&mut args, name, ..)?,
            "--scaffold-links" => cfg.scaffold_links = true,
            "--length-threshold" => cfg.length_threshold = option_number(&mut args, name, ..)?,
            "--mapping-k" => cfg.mapping_k = option_number(&mut args, name, 1..)?,
            "--frame-size" => cfg.frame_size = option_number(&mut args, name, 1..)?,
            "--linkage-distance" => cfg.read_linkage_distance = option_number(&mut args, name, ..)?,
            "--tail-threshold" => cfg.tail_threshold = option_number(&mut args, name, ..)?,
            "--count-threshold" => cfg.count_threshold = option_number(&mut args, name, ..)?,
            "--bin-load" => cfg.bin_load = true,
            "--debug" => cfg.debug = true,
            "--tmp-dir" => cfg.tmpdir = option_value(&mut args, name)?.into(),
            "--ref" => cfg.refpath = Some(option_value(&mut args, name)?.into()),
            "--" => {
                positional.extend(args);
                break;
            }
            _ if name.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {name}")));
            }
            _ => positional.push(arg),
        }
    }

    let [graph, dataset, output_dir] = <[OsString; 3]>::try_from(positional).map_err(|_| {
        invalid_option("expected a graph, read-cloud dataset, and output directory")
    })?;
    cfg.graph = graph.into();
    cfg.dataset = dataset.into();
    cfg.output_dir = output_dir.into();
    Ok(Some(cfg))
}

fn read_graph(
    cfg: &Config,
    graph: &mut Graph,
    names: &mut IdMapper<String>,
) -> io::Result<GfaReader> {
    let mut reader = GfaReader::new(&cfg.graph);
    reader.to_graph(graph, Some(names))?;
    eprintln!(
        "GFA segments: {}, links: {}, paths: {}",
        reader.num_edges(),
        reader.num_links(),
        reader.num_paths(),
    );
    Ok(reader)
}

fn parse_repetitive_edges(
    graph: &Graph,
    assembly_info: &Path,
    names: &IdMapper<String>,
) -> io::Result<BTreeSet<EdgeId>> {
    let mut lines = BufReader::new(File::open(assembly_info)?).lines();
    lines.next().transpose()?;
    let mut repetitions = BTreeSet::new();
    let mut length = 0;
    for line in lines {
        let line = line?;
        let fields: Vec<_> = line.split_whitespace().collect();
        if fields.is_empty() {
            continue;
        }
        if fields.len() != 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid assembly_info.txt row",
            ));
        }
        if fields[4] != "Y" {
            continue;
        }
        let mut path = fields[7];
        while let Some((number, rest)) = path.split_once(',') {
            if number != "*" {
                let name = format!("edge_{number}");
                let index = names.find_index(&name).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("unknown repetitive edge {name}"),
                    )
                })?;
                let edge = EdgeId::new(index as u64);
                repetitions.extend([edge, graph.conjugate_edge(edge)]);
                length += graph.edge_length(edge);
            }
            path = rest;
        }
    }
    eprintln!(
        "{} repetitive edges, total length: {length}",
        repetitions.len()
    );
    Ok(repetitions)
}

fn get_length_threshold(cfg: &Config) -> usize {
    match cfg.mode {
        ResolutionMode::Diploid => 0,
        ResolutionMode::Meta => cfg.length_threshold,
    }
}

fn get_trusted_contig_links(
    repetitive_edges: &BTreeSet<EdgeId>,
    graph: &Graph,
    gfa: &GfaReader,
) -> LinkMap {
    let mut links = LinkMap::new();
    for path in gfa.paths() {
        let simple: Vec<_> = path
            .edges
            .iter()
            .copied()
            .filter(|edge| !repetitive_edges.contains(edge))
            .collect();
        for pair in simple.windows(2) {
            links.entry(pair[0]).or_default().insert(pair[1]);
            links
                .entry(graph.conjugate_edge(pair[1]))
                .or_default()
                .insert(graph.conjugate_edge(pair[0]));
        }
    }
    links
}

fn get_repeat_resolution_results(
    cfg: &Config,
    graph: &Graph,
    gfa: &GfaReader,
    barcodes: &FrameBarcodeIndexInfoExtractor<'_>,
    names: &IdMapper<String>,
) -> io::Result<VertexResults> {
    let length_threshold = get_length_threshold(cfg);
    let output_path = cfg.output_dir.join("vertex_stats.tsv");
    let scorer = LinkIndexGraphConstructor::new(
        graph,
        barcodes,
        cfg.graph_score_threshold,
        cfg.tail_threshold,
        length_threshold,
        cfg.count_threshold,
        cfg.nthreads,
    )
    .construct_score_function();
    let score = |first: EdgeId, second: EdgeId| {
        let edge = ScaffoldEdge::new(
            ScaffoldVertex::from(first),
            ScaffoldVertex::from(second),
            0,
            0.0,
            0,
        );
        scorer.get_score(&edge)
    };
    eprintln!("Constructed score function");

    match cfg.mode {
        ResolutionMode::Diploid => {
            let links = LinkMap::new();
            let resolver = VertexResolver::new(
                graph,
                graph,
                &links,
                cfg.graph_score_threshold,
                cfg.rel_threshold,
            );
            let result = resolver.resolve_vertices(score);
            resolver.print_vertex_results(&result, &output_path, names)?;
            Ok(result)
        }
        ResolutionMode::Meta => {
            let assembly_info = cfg
                .assembly_info
                .as_deref()
                .ok_or_else(|| invalid_option("meta mode requires --assembly-info"))?;
            let repeats = parse_repetitive_edges(graph, assembly_info, names)?;
            let contracted =
                DbgContractedGraphFactory::new(graph, |edge| !repeats.contains(&edge)).construct();
            eprintln!("Total contracted graph vertices: {}", contracted.size());
            let links = get_trusted_contig_links(&repeats, graph, gfa);
            let resolver = VertexResolver::new(
                &contracted,
                graph,
                &links,
                cfg.graph_score_threshold,
                cfg.rel_threshold,
            );
            let result = resolver.resolve_vertices(score);
            resolver.print_vertex_results(&result, &output_path, names)?;
            Ok(result)
        }
    }
}

fn resolve_complex_vertices(
    cfg: &Config,
    graph: &mut Graph,
    barcodes: &FrameBarcodeIndex,
    names: &IdMapper<String>,
    gfa: &GfaReader,
) -> io::Result<()> {
    let results = get_repeat_resolution_results(
        cfg,
        graph,
        gfa,
        &FrameBarcodeIndexInfoExtractor::new(barcodes, graph.view().core()),
        names,
    )?;
    let mut paths = PathContainer::new();
    PathExtractor::new(graph).extract_paths(&mut paths, &results)?;
    eprintln!("Extracted paths");

    let mut graph_output = BufWriter::new(File::create(cfg.output_dir.join("assembly_graph.gfa"))?);
    let mut gfa_writer = GfaPathWriter::with_naming(
        graph,
        &mut graph_output,
        map_naming_f(names, None),
        Version::GfaV12,
    );
    gfa_writer.write_segments_and_links("SPAdes", PACKAGE_VERSION.trim())?;
    let fasta = cfg.output_dir.join("contigs.fasta");
    ContigWriter::new(graph, DefaultContigNameGenerator).output_paths(
        &paths,
        &mut [
            &mut ContigWriter::basic_fasta_writer(fasta),
            &mut |storage| gfa_writer.write_scaffold_paths(storage),
        ],
    )?;
    graph_output.flush()?;

    if cfg.mode == ResolutionMode::Diploid {
        let resolved = GraphResolver.transform_graph(graph, &paths, &results)?;
        TransformedGraphIo::new(names).print_graph(graph, &resolved, &cfg.output_dir)?;
    }
    Ok(())
}

pub fn run(mut cfg: Config) -> io::Result<()> {
    eprintln!("SpLitteR");
    cfg.nthreads = cfg.nthreads.min(available_threads());
    eprintln!("Maximum # of threads to use: {}", cfg.nthreads);
    let mut dataset = DataSet::<LibraryData>::from_path(&cfg.dataset)?;
    let library = dataset
        .libraries()
        .get(cfg.libindex)
        .ok_or_else(|| invalid_option("invalid library index"))?;
    if !matches!(
        library.library_type(),
        LibraryType::Clouds10x | LibraryType::TellSeqReads
    ) {
        return Err(invalid_option(
            "only 10x and TellSeq read-cloud libraries are supported",
        ));
    }
    fs::create_dir_all(&cfg.output_dir)?;
    fs::create_dir_all(&cfg.tmpdir)?;
    init_libs(&mut dataset, cfg.nthreads, &cfg.tmpdir)?;

    eprintln!("Loading graph");
    let mut names = IdMapper::default();
    let mut graph = Graph::new(cfg.k);
    let gfa = read_graph(&cfg, &mut graph, &mut names)?;
    eprintln!(
        "Graph loaded. Total vertices: {}, total edges: {}",
        graph.size(),
        graph.e_size()
    );

    let started = Instant::now();
    eprintln!("Building barcode index");
    let mut barcodes = FrameBarcodeIndex::new(cfg.frame_size);
    construct_barcode_index(
        &mut barcodes,
        &dataset.libraries()[cfg.libindex],
        &graph,
        &cfg.tmpdir,
        cfg.nthreads,
        cfg.frame_size,
        cfg.mapping_k,
        cfg.bin_load,
        cfg.debug,
    )?;
    if !xmath::eq(cfg.sampling_factor, 1.0) {
        eprintln!(
            "Downsampling the barcode index with factor {}",
            cfg.sampling_factor
        );
        barcodes = downsample_barcode_index(&graph, &barcodes, cfg.sampling_factor, cfg.seed)?;
    }
    resolve_complex_vertices(&cfg, &mut graph, &barcodes, &names, &gfa)?;
    write_time_trace(started)
}

fn write_time_trace(started: Instant) -> io::Result<()> {
    let mut output = BufWriter::new(File::create("time_trace_.json")?);
    writeln!(
        output,
        "{{\"traceEvents\":[{{\"name\":\"Containment index\",\"ph\":\"X\",\"ts\":0,\"dur\":{},\"pid\":{},\"tid\":0}}]}}",
        started.elapsed().as_micros(),
        std::process::id(),
    )?;
    output.flush()
}
