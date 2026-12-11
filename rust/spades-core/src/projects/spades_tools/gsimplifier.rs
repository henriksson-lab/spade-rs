// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fs::{File, create_dir_all, read_to_string};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    graph_support::detail_coverage::FlankingCoverage,
};
use crate::common::io::{
    append_suffix,
    binary::{graph_pack::BasePackIo, io_base::IoBase},
    graph::gfa_writer::GfaWriter,
    utils::edge_namer::id_naming_f,
};
use crate::common::math::xmath;
use crate::common::pipeline::graph_pack::{GraphPack, GraphPackOptions};
use crate::common::stages::simplification_pipeline::simplification_settings::SimplifInfoContainer;
use crate::common::toolchain::{edge_label_helper::EdgeLabelHelper, utils::load_base_graph};
use crate::include::k_range::{MAX_K, MIN_K};
use crate::projects::cds_subgraphs::profile_storage::EdgeProfileStorage;

use super::{
    invalid_option, option_number, option_value, position_storage::PositionStorage,
    simplification::simplify,
};

pub const USAGE: &str = "Usage: spades-gsimplifier <graph.gfa|graph-prefix> <output-prefix> -k KMER --read-length LENGTH [options]
Simplify an assembly graph and update its annotations.
  --gfa                      Write GFA (default unless --spades-gp is selected)
  --spades-gp                Save the native SPAdes graph pack
  --use-cov-ratios           Enable operations based on coverage ratios
  -c, --coverage VALUE       Mean coverage, or auto with --dead-ends (default: 0)
  -t, --threads COUNT        Number of threads
  -p, --profile PATH         Edge coverage profiles across samples
  -s, --stop-codons PATH     Stop-codon positions
  -d, --dead-ends PATH       Dead ends of the original graph
  --tmpdir PATH              Scratch directory (default: <output-prefix>.tmp)
  -h, --help                 Show help";

const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

pub struct GraphConfig {
    pub k: u32,
    pub read_length: usize,
    pub coverage: Option<String>,
    pub graph: PathBuf,
    pub tmpdir: PathBuf,
    pub edge_profile: Option<PathBuf>,
    pub stop_codons: Option<PathBuf>,
    pub dead_ends: Option<PathBuf>,
    pub outfile: PathBuf,
    pub save_gfa: bool,
    pub save_gp: bool,
    pub use_cov_ratios: bool,
    pub nthreads: usize,
}

pub fn process_cmdline(
    mut args: impl Iterator<Item = OsString>,
) -> io::Result<Option<GraphConfig>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut result = GraphConfig {
        k: 0,
        read_length: 0,
        coverage: None,
        graph: PathBuf::new(),
        tmpdir: PathBuf::new(),
        edge_profile: None,
        stop_codons: None,
        dead_ends: None,
        outfile: PathBuf::new(),
        save_gfa: false,
        save_gp: false,
        use_cov_ratios: false,
        nthreads: available / 2 + 1,
    };
    let mut positional = Vec::new();
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("--gfa") => result.save_gfa = true,
            Some("--spades-gp") => result.save_gp = true,
            Some("--use-cov-ratios") => result.use_cov_ratios = true,
            Some("-k") => result.k = option_number(&mut args, "-k", MIN_K as u32..MAX_K as u32)?,
            Some("--read-length") => {
                result.read_length = option_number(&mut args, "--read-length", 1..)?
            }
            Some("-c" | "--coverage") => {
                result.coverage = Some(
                    option_value(&mut args, "--coverage")?
                        .into_string()
                        .map_err(|_| invalid_option("--coverage must be a number or auto"))?,
                );
            }
            Some("-t" | "--threads") => {
                result.nthreads = option_number(&mut args, "--threads", 1_usize..)?.min(available)
            }
            Some("-p" | "--profile") => {
                result.edge_profile = Some(option_value(&mut args, "--profile")?.into())
            }
            Some("-s" | "--stop-codons") => {
                result.stop_codons = Some(option_value(&mut args, "--stop-codons")?.into())
            }
            Some("-d" | "--dead-ends") => {
                result.dead_ends = Some(option_value(&mut args, "--dead-ends")?.into())
            }
            Some("--tmpdir") => result.tmpdir = option_value(&mut args, "--tmpdir")?.into(),
            Some("-h" | "--help") => return Ok(None),
            Some("--") => {
                positional.extend(args.map(PathBuf::from));
                break;
            }
            Some(option) if option.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ => positional.push(PathBuf::from(option)),
        }
    }
    let [graph, outfile] = positional
        .try_into()
        .map_err(|_| invalid_option("expected a graph and output prefix"))?;
    result.graph = graph;
    result.outfile = outfile;
    if result.k == 0 || result.read_length == 0 {
        return Err(invalid_option("-k and --read-length are required"));
    }
    if result.coverage.as_deref() == Some("auto") && result.dead_ends.is_none() {
        return Err(invalid_option("--coverage auto requires --dead-ends"));
    }
    if result.tmpdir.as_os_str().is_empty() {
        result.tmpdir = append_suffix(&result.outfile, ".tmp");
    }
    Ok(Some(result))
}

pub fn determine_sample_cnt(profile_path: &Path) -> io::Result<usize> {
    let mut input = BufReader::new(File::open(profile_path)?);
    let mut header = String::new();
    input.read_line(&mut header)?;
    header
        .split_whitespace()
        .count()
        .checked_sub(1)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty edge coverage profile"))
}

fn read_deadend_names(filename: &Path) -> io::Result<BTreeSet<String>> {
    Ok(read_to_string(filename)?
        .split_whitespace()
        .map(str::to_owned)
        .collect())
}

fn fill_flanking_from_average(graph: &mut Graph, flanking: FlankingCoverage) {
    let edges: Vec<_> = graph.edges().collect();
    for edge in edges {
        let length = graph.edge_length(edge).min(flanking.averaging_range());
        let raw_flank = xmath::round(graph.coverage(edge) * length as f64) as u32;
        flanking.set_raw_coverage(graph.core_mut(), edge, raw_flank);
    }
}

fn is_dead_end(graph: &Graph, vertex: VertexId) -> bool {
    graph.incoming_edge_count(vertex) == 0 || graph.outgoing_edge_count(vertex) == 0
}

fn is_dead_end_edge(graph: &Graph, edge: EdgeId) -> bool {
    is_dead_end(graph, graph.edge_start(edge)) || is_dead_end(graph, graph.edge_end(edge))
}

fn determine_avg_coverage(graph: &Graph) -> f64 {
    let mut sum = 0.0;
    for edge in graph.canonical_edges() {
        if is_dead_end(graph, graph.edge_start(edge)) {
            sum += graph.coverage(edge);
        }
        if is_dead_end(graph, graph.edge_end(edge)) {
            sum += graph.coverage(edge);
        }
    }
    sum / 2.0
}

pub fn run(config: GraphConfig) -> io::Result<()> {
    if config.nthreads == 0 {
        return Err(invalid_option("worker count must be positive"));
    }
    create_dir_all(&config.tmpdir)?;
    let mut pack = GraphPack::new(
        config.k,
        &config.tmpdir,
        &[] as &[&[u8]],
        GraphPackOptions {
            library_count: 0,
            flanking_range: 50,
            max_mapping_gap: 0,
            max_gap_diff: 0,
            nthreads: config.nthreads,
        },
        true,
    );
    pack.set_attached(pack.kmer_mapper_handler(), true);
    let names = EdgeLabelHelper::new(load_base_graph(&mut pack.graph, &config.graph)?);
    fill_flanking_from_average(&mut pack.graph, pack.flanking_coverage);

    if let Some(path) = &config.dead_ends {
        let dead_ends = read_deadend_names(path)?;
        let graph = &pack.graph;
        let mut undead_ends = BTreeSet::new();
        for edge in graph.canonical_edges() {
            if is_dead_end_edge(graph, edge) && !dead_ends.contains(&names.label(edge)) {
                undead_ends.insert(edge);
                undead_ends.insert(graph.conjugate_edge(edge));
            }
        }
        for edge in undead_ends {
            pack.edge_quality.add_quality(graph, edge, 1000.0);
        }
        pack.set_attached(pack.edge_quality_handler(), true);
    }

    let profiles = if let Some(path) = &config.edge_profile {
        let storage = EdgeProfileStorage::new(determine_sample_cnt(path)?);
        storage.load(
            &pack.graph,
            BufReader::new(File::open(path)?),
            &names,
            false,
        )?;
        storage.attach(&mut pack.graph);
        Some(storage)
    } else {
        None
    };
    let stop_codons = if let Some(path) = &config.stop_codons {
        let storage = PositionStorage::default();
        storage.load(&pack.graph, BufReader::new(File::open(path)?), &names)?;
        storage.attach(&mut pack.graph);
        Some(storage)
    } else {
        None
    };
    let mean_coverage = match config.coverage.as_deref() {
        None => 0.0,
        Some("auto") if config.dead_ends.is_some() => determine_avg_coverage(&pack.graph),
        Some("auto") => return Err(invalid_option("--coverage auto requires --dead-ends")),
        Some(raw) => raw
            .parse::<f64>()
            .ok()
            .filter(|value| value.is_finite() && *value >= 0.0)
            .ok_or_else(|| invalid_option("--coverage must be a nonnegative number or auto"))?,
    };
    let mut info = SimplifInfoContainer::default();
    info.set_main_iteration(true)
        .set_read_length(config.read_length)
        .set_chunk_cnt(200.min(config.nthreads))
        .set_detected_mean_coverage(mean_coverage)
        .set_detected_coverage_bound((mean_coverage / 50.0).max(2.5));

    simplify(&mut pack, info, config.use_cov_ratios, None)?;

    if let Some(parent) = config
        .outfile
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
    {
        create_dir_all(parent)?;
    }
    if config.save_gp {
        BasePackIo::default().save(&config.outfile, &pack)?;
    }
    let graph = &pack.graph;
    if config.save_gfa || !config.save_gp {
        let mut output = BufWriter::new(File::create(append_suffix(&config.outfile, ".gfa"))?);
        GfaWriter::new(graph, &mut output)
            .write_segments_and_links("SPAdes", PACKAGE_VERSION.trim())?;
        output.flush()?;
    }
    if let Some(profiles) = profiles {
        let mut output = BufWriter::new(File::create(append_suffix(&config.outfile, ".tsv"))?);
        profiles.save(graph, &mut output, id_naming_f(""))?;
        output.flush()?;
    }
    if let Some(stop_codons) = stop_codons {
        let mut output = BufWriter::new(File::create(append_suffix(&config.outfile, ".stops"))?);
        stop_codons.save(graph, &mut output, id_naming_f(""))?;
        output.flush()?;
    }
    if config.dead_ends.is_some() {
        let mut output = BufWriter::new(File::create(append_suffix(&config.outfile, ".deadends"))?);
        for edge in graph.canonical_edges() {
            if is_dead_end_edge(graph, edge) && !pack.edge_quality.is_positive_quality(graph, edge)
            {
                writeln!(output, "{}", edge.int_id())?;
            }
        }
        output.flush()?;
    }
    Ok(())
}
