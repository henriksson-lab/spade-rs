// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeSet,
    ffi::OsString,
    fs::{self, File},
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
    thread,
};

use crate::{
    common::{
        assembly_graph::core::graph::{EdgeId, Graph},
        configs::launch_info::init_libs,
        io::{
            graph::gfa_reader::{GfaPath, GfaReader},
            utils::id_mapper::IdMapper,
        },
        library::{library::DataSet, library_data::LibraryData},
    },
    projects::spades_tools::{invalid_option, option_number, option_value},
};

use super::{
    alpha_assigner::{AlphaAssigner, CorrectionAssigner, PropagationAssigner},
    alpha_propagation::AlphaPropagator,
    binning::{
        Binning, LabelInitializer, OutputOptions, Scaffold, ScaffoldPath, SoftBinsAssignment,
    },
    binning_assignment_strategy::BinningAssignmentStrategy,
    format_number,
    labels_propagation::LabelsPropagation,
    link_index::{GraphLinkIndex, LinkIndex},
    majority_length_strategy::MajorityLengthBinningAssignmentStrategy,
    max_likelihood_strategy::MaxLikelihoodBinningAssignmentStrategy,
    paired_end::fill_paired_end_links,
    read_splitting::split_and_write_reads,
};

pub trait BinningRefiner {
    fn refine_binning(&self, origin_state: &SoftBinsAssignment) -> SoftBinsAssignment;
}

pub const USAGE: &str = "\
Usage: binspreader <graph.gfa> <binning.tsv> <output> [options]
  --paths FILE          Use contig paths from FILE
  --dataset YAML        Use a SPAdes dataset description
  -l INDEX              Library index (default 0)
  -t THREADS            Maximum worker threads
  -e FLOAT              Relative convergence tolerance
  -n ITERATIONS         Maximum iterations
  -m                    Allow multiple bin assignments
  -Smax | -Smle         Majority-length or maximum-likelihood bin assignment
  -Rcorr | -Rprop       Correction or propagation refiner
  --cami                Use CAMI bioboxes binning format
  --zero-bin            Emit bin 0 for unbinned sequences
  --tall-multi          Emit one row per sequence and bin
  --bin-dist            Estimate pairwise bin distances
  -la FLOAT             Correction alpha for labeled data
  --sparse-propagation  Reduce alpha gradually away from binned edges
  --no-unbinned-bin     Disable the special unbinned label
  -ma FLOAT             Sparse propagation alpha
  -lt LENGTH            Maximum edge length for sparse propagation
  -db DISTANCE          Maximum sparse propagation distance
  -r, --reads           Split paired reads by bin
  -b, --bin-weight NUM  Read bin weight threshold
  --bin-load            Load cached binary paired-end data
  --debug               Dump links and preserve scratch data
  --tmp-dir DIR         Scratch directory (default tmp)";

#[derive(Clone, Copy)]
enum AssignStrategy {
    MajorityLength,
    MaxLikelihood,
}

#[derive(Clone, Copy)]
enum RefinerType {
    Propagation,
    Correction,
}

pub struct Config {
    graph: PathBuf,
    binning_file: PathBuf,
    prefix: PathBuf,
    path_file: Option<PathBuf>,
    nthreads: usize,
    dataset: Option<PathBuf>,
    tmpdir: PathBuf,
    libindex: Option<usize>,
    assignment_strategy: AssignStrategy,
    eps: f64,
    niter: usize,
    labeled_alpha: f64,
    no_unbinned_bin: bool,
    alpha_propagation: bool,
    metaalpha: f64,
    length_threshold: usize,
    distance_bound: usize,
    allow_multiple: bool,
    refiner_type: RefinerType,
    bin_load: bool,
    debug: bool,
    bin_dist: bool,
    out_options: OutputOptions,
    split_reads: bool,
    bin_weight_threshold: f64,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            graph: PathBuf::new(),
            binning_file: PathBuf::new(),
            prefix: PathBuf::new(),
            path_file: None,
            nthreads: available_threads() / 2 + 1,
            dataset: None,
            tmpdir: PathBuf::from("tmp"),
            libindex: None,
            assignment_strategy: AssignStrategy::MaxLikelihood,
            eps: 1e-5,
            niter: 5000,
            labeled_alpha: 0.6,
            no_unbinned_bin: false,
            alpha_propagation: false,
            metaalpha: 0.6,
            length_threshold: 5000,
            distance_bound: 10000,
            allow_multiple: false,
            refiner_type: RefinerType::Correction,
            bin_load: false,
            debug: false,
            bin_dist: false,
            out_options: OutputOptions::default(),
            split_reads: false,
            bin_weight_threshold: 0.1,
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
            "--paths" => cfg.path_file = Some(option_value(&mut args, name)?.into()),
            "--dataset" => cfg.dataset = Some(option_value(&mut args, name)?.into()),
            "-l" => cfg.libindex = Some(option_number(&mut args, name, ..)?),
            "-t" => cfg.nthreads = option_number(&mut args, name, 1..)?,
            "-e" => cfg.eps = option_number(&mut args, name, ..)?,
            "-n" => cfg.niter = option_number(&mut args, name, ..)?,
            "-m" => cfg.allow_multiple = true,
            "-Smax" => cfg.assignment_strategy = AssignStrategy::MajorityLength,
            "-Smle" => cfg.assignment_strategy = AssignStrategy::MaxLikelihood,
            "-Rcorr" => cfg.refiner_type = RefinerType::Correction,
            "-Rprop" => cfg.refiner_type = RefinerType::Propagation,
            "--cami" => cfg.out_options.cami = true,
            "--zero-bin" => cfg.out_options.emit_zero_bin = true,
            "--tall-multi" => cfg.out_options.tall_multi = true,
            "--bin-dist" => cfg.bin_dist = true,
            "-la" => cfg.labeled_alpha = option_number(&mut args, name, ..)?,
            "--sparse-propagation" => cfg.alpha_propagation = true,
            "--no-unbinned-bin" => cfg.no_unbinned_bin = true,
            "-ma" => cfg.metaalpha = option_number(&mut args, name, ..)?,
            "-lt" => cfg.length_threshold = option_number(&mut args, name, ..)?,
            "-db" => cfg.distance_bound = option_number(&mut args, name, ..)?,
            "-r" | "--reads" => cfg.split_reads = true,
            "-b" | "--bin-weight" => cfg.bin_weight_threshold = option_number(&mut args, name, ..)?,
            "--bin-load" => cfg.bin_load = true,
            "--debug" => cfg.debug = true,
            "--tmp-dir" => cfg.tmpdir = option_value(&mut args, name)?.into(),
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

    let [graph, binning_file, prefix] = <[OsString; 3]>::try_from(positional).map_err(|_| {
        invalid_option("expected a graph, input binning file, and output directory")
    })?;
    cfg.graph = graph.into();
    cfg.binning_file = binning_file.into();
    cfg.prefix = prefix.into();
    Ok(Some(cfg))
}

fn get_strategy(cfg: &Config) -> Box<dyn BinningAssignmentStrategy> {
    match cfg.assignment_strategy {
        AssignStrategy::MajorityLength => Box::new(MajorityLengthBinningAssignmentStrategy::new(
            cfg.allow_multiple,
        )),
        AssignStrategy::MaxLikelihood => Box::new(MaxLikelihoodBinningAssignmentStrategy::new(
            cfg.allow_multiple,
        )),
    }
}

fn get_alpha_assigner<'g>(
    cfg: &Config,
    links: &LinkIndex<'g>,
    graph: &'g Graph,
    binning: &Binning<'g>,
) -> io::Result<Box<dyn AlphaAssigner + 'g>> {
    match cfg.refiner_type {
        RefinerType::Propagation => Ok(Box::new(PropagationAssigner::new(graph))),
        RefinerType::Correction if !cfg.alpha_propagation => {
            Ok(Box::new(CorrectionAssigner::new(graph, cfg.labeled_alpha)))
        }
        RefinerType::Correction => {
            let alpha_mask = AlphaPropagator::new(
                graph,
                links,
                cfg.metaalpha,
                cfg.eps,
                cfg.niter,
                cfg.length_threshold,
                cfg.distance_bound,
                cfg.prefix.join("alpha_stats.tsv"),
                cfg.nthreads,
            )
            .get_alpha_mask(binning)?;
            Ok(Box::new(CorrectionAssigner::with_distance(
                graph,
                alpha_mask,
                cfg.labeled_alpha,
            )))
        }
    }
}

fn load_scaffold_paths(
    filename: &Path,
    graph: &Graph,
    names: &IdMapper<String>,
    links: &mut GraphLinkIndex<'_>,
) -> io::Result<(Vec<Scaffold>, usize)> {
    let mut lines = BufReader::new(File::open(filename)?).lines();
    let mut paths = Vec::new();
    let mut added = 0;
    while let Some(name) = lines.next().transpose()? {
        let mut path = ScaffoldPath::new();
        let mut last = None;
        loop {
            let line = lines.next().transpose()?.ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("missing segment for {name}"),
                )
            })?;
            let continued = line.ends_with(';');
            if !name.ends_with('\'') {
                let segment = line.trim_end_matches(';');
                let mut first = true;
                for token in segment.split(',') {
                    let end = token.bytes().take_while(u8::is_ascii_digit).count();
                    let id = names.find_index(&token[..end]).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("unknown segment {token} in {name}"),
                        )
                    })?;
                    let edge = EdgeId::new(id as u64);
                    let edge = match token.as_bytes().get(end) {
                        Some(b'+') => edge,
                        Some(b'-') => graph.conjugate_edge(edge),
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("missing orientation in {token}"),
                            ));
                        }
                    };
                    if first {
                        if let Some(previous) = last {
                            links.add(previous, edge, 1.0);
                            added += 1;
                        }
                        first = false;
                    }
                    path.insert(edge);
                    last = Some(edge);
                }
            }
            if !continued {
                break;
            }
        }
        if !name.ends_with('\'') {
            paths.push((name, path));
        }
    }
    Ok((paths, added))
}

fn gfa_scaffold_paths(input: &[GfaPath], links: &mut GraphLinkIndex<'_>) -> (Vec<Scaffold>, usize) {
    let mut paths: Vec<Scaffold> = Vec::new();
    let mut added = 0;
    let mut last = None;
    for path in input {
        let name = path.name.as_str();
        let name = match (name.rfind('.'), name.rfind('_')) {
            (Some(dot), Some(separator)) if name.starts_with("NODE_") && dot < separator => {
                &name[..separator]
            }
            _ => name,
        };
        if paths.last().is_none_or(|(previous, _)| previous != name) {
            paths.push((name.to_owned(), ScaffoldPath::new()));
        } else if let (Some(previous), Some(&first)) = (last, path.edges.first()) {
            links.add(previous, first, 1.0);
            added += 1;
        }
        last = path.edges.last().copied();
        paths
            .last_mut()
            .expect("scaffold initialized")
            .1
            .extend(path.edges.iter().copied());
    }
    (paths, added)
}

fn write_distances(
    cfg: &Config,
    binning: &Binning<'_>,
    labels: &SoftBinsAssignment,
) -> io::Result<()> {
    let distance = binning.bin_distance(labels, false);
    let mut output = BufWriter::new(File::create(cfg.prefix.join("bin_dist.tsv"))?);
    for label in binning.bin_labels().values() {
        write!(output, "\t{label}")?;
    }
    writeln!(output)?;
    for (i, row) in distance.iter().enumerate() {
        write!(output, "{}", binning.bin_labels()[&i])?;
        for &score in row {
            write!(output, "\t{}", format_number(score, 6))?;
        }
        writeln!(output)?;
    }
    output.flush()
}

pub fn run(mut cfg: Config) -> io::Result<()> {
    cfg.nthreads = cfg.nthreads.min(available_threads());
    eprintln!("Binning refiner & propagator");
    eprintln!("Maximum # of threads to use: {}", cfg.nthreads);
    for (kind, path) in [("Graph", &cfg.graph), ("Input binning", &cfg.binning_file)] {
        if !path.try_exists()? {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("{kind} file {} does not exist", path.display()),
            ));
        }
    }

    let mut dataset = DataSet::<LibraryData>::default();
    if let Some(path) = &cfg.dataset {
        dataset.load(path)?;
        let selected = cfg.libindex.get_or_insert(0);
        if *selected >= dataset.lib_count() {
            return Err(invalid_option("invalid library index"));
        }
    } else if cfg.libindex.is_some() || cfg.split_reads {
        return Err(invalid_option(
            "a dataset is required to select a library or split reads",
        ));
    }
    let existing_scratch = cfg.tmpdir.try_exists()?;
    if existing_scratch && !cfg.bin_load {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "temporary directory {} already exists",
                cfg.tmpdir.display()
            ),
        ));
    }
    fs::create_dir_all(&cfg.tmpdir)?;
    let result = run_binning(&cfg, &mut dataset);
    if !existing_scratch && !cfg.debug {
        let cleanup = fs::remove_dir_all(&cfg.tmpdir);
        result.and(cleanup)?;
    } else {
        result?;
    }
    eprintln!("Binning refining & propagation finished");
    Ok(())
}

fn run_binning(cfg: &Config, dataset: &mut DataSet<LibraryData>) -> io::Result<()> {
    let strategy = get_strategy(cfg);
    let mut names = IdMapper::default();
    let mut graph = Graph::new(0);
    let mut gfa = GfaReader::new(&cfg.graph);
    let k = gfa.to_graph(&mut graph, Some(&mut names))?;
    eprintln!(
        "GFA segments: {}, links: {}, paths: {}, jumps: {}",
        gfa.num_edges(),
        gfa.num_links(),
        gfa.num_paths(),
        gfa.num_gaplinks()
    );
    if k == u32::MAX {
        eprintln!("Graph seems to be multiplexed");
    } else {
        eprintln!("Detected k: {k}");
        if graph.k() != k || (k != 0 && k % 2 == 0) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "graph k-mer length must be odd",
            ));
        }
    }
    eprintln!(
        "Graph loaded. Total vertices: {}, total edges: {}",
        graph.size(),
        graph.e_size()
    );

    let mut links = GraphLinkIndex::new(&graph);
    for &(first, second) in gfa.jumps() {
        links.add(first, second, 1.0);
    }
    let (paths, added) = match &cfg.path_file {
        Some(filename) if filename.try_exists()? => {
            eprintln!("Using contig paths from {}", filename.display());
            load_scaffold_paths(filename, &graph, &names, &mut links)?
        }
        _ => {
            eprintln!("Using scaffold paths from GFA");
            gfa_scaffold_paths(gfa.paths(), &mut links)
        }
    };
    eprintln!("Added {added} additional scaffold links");
    eprintln!("Processed total {} scaffold paths", paths.len());
    let mut binning = Binning::new(&graph);
    binning.init_scaffolds(paths);

    let mut paired_links = LinkIndex::new(&graph);
    if cfg.libindex.is_some() || cfg.split_reads {
        init_libs(dataset, cfg.nthreads, &cfg.tmpdir)?;
    }
    if let Some(index) = cfg.libindex {
        let library = &mut dataset.libraries_mut()[index];
        if library.is_paired() {
            eprintln!("Processing paired-end reads");
            fill_paired_end_links(
                &mut paired_links,
                library,
                &graph,
                &cfg.tmpdir,
                cfg.nthreads,
                cfg.bin_load,
                cfg.debug,
            )?;
            for (first, row) in paired_links.iter() {
                for link in row.iter() {
                    if link.w != 1.0 && first <= link.e {
                        links.increment(first, link.e, link.w.log2());
                    }
                }
            }
        } else {
            eprintln!("Only paired-end libraries are supported for links");
        }
    }

    let add_unbinned_bin = !cfg.no_unbinned_bin && cfg.alpha_propagation;
    binning.load_binning(&cfg.binning_file, cfg.out_options.cami, add_unbinned_bin)?;
    eprintln!("Initial binning:\n{binning}");
    if cfg.prefix.try_exists()? {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!("output directory {} already exists", cfg.prefix.display()),
        ));
    }
    fs::create_dir_all(&cfg.prefix)?;
    let alpha_assigner = get_alpha_assigner(cfg, &links, &graph, &binning)?;
    let origin =
        LabelInitializer::new(&graph, cfg.length_threshold, add_unbinned_bin).init_labels(&binning);
    let alpha = alpha_assigner.get_alpha_assignment(&origin);
    let nonpropagating = if add_unbinned_bin {
        binning
            .unbinned_edges()
            .iter()
            .copied()
            .filter(|&edge| graph.edge_length(edge) >= cfg.length_threshold)
            .collect()
    } else {
        BTreeSet::new()
    };
    let refiner = LabelsPropagation::new(
        &graph,
        &links,
        alpha,
        nonpropagating,
        cfg.eps,
        cfg.niter,
        cfg.nthreads,
    );
    let labels = refiner.refine_binning(&origin);
    eprintln!("Assigning edges & scaffolds to bins");
    binning.assign_bins(&labels, &*strategy);
    eprintln!("Final binning:\n{binning}");
    binning.write_to_binning_file(&cfg.prefix, cfg.out_options, &labels, &*strategy, &names)?;

    if cfg.bin_dist {
        write_distances(cfg, &binning, &labels)?;
    }
    if cfg.debug {
        paired_links.dump(&cfg.prefix.join("pe_links.tsv"), &names)?;
        links.dump(&cfg.prefix.join("graph_links.tsv"), &names)?;
    }
    if cfg.split_reads {
        eprintln!("Splitting reads started");
        split_and_write_reads(
            &graph,
            &mut dataset.libraries_mut()[0],
            &binning,
            &labels,
            &*strategy,
            &cfg.tmpdir,
            &cfg.prefix,
            cfg.nthreads,
            cfg.bin_weight_threshold,
        )?;
        eprintln!("Splitting reads ended");
    }
    Ok(())
}
