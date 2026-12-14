// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::{OsStr, OsString},
    fs::File,
    io::{self, BufReader},
    path::{Path, PathBuf},
    thread,
};

use serde::Deserialize;

use crate::common::alignment::{
    bwa_index::{AlignmentMode, GraphAligner},
    pacbio::{
        g_aligner::{GAligner, OneReadMapping},
        gap_dijkstra::{DijkstraParams, EndsClosingConfig, GapClosingConfig},
        gap_filler::GAlignerConfig,
    },
};
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::configs::aligner_config::PacbioProcessor;
use crate::common::io::{
    binary::io_base::load,
    graph::gfa_reader::GfaReader,
    reads::{
        file_read_flags::FileReadFlags,
        file_reader::FileReadStream,
        read_stream::{ReadStream, ReadStreamSource},
        single_read::SingleRead,
        wrapper_collection::FixingWrapper,
    },
    utils::{
        edge_namer::{CanonicalEdgeHelper, map_naming_f},
        id_mapper::IdMapper,
    },
};

use super::mapping_printer::MappingPrinterHub;

pub const USAGE: &str = "spaligner <config.yaml> -d, --datatype <nanopore|pacbio> -s, --sequences <reads> -g, --graph <graph> -k, --kmer <k> [-t, --threads <threads>] [-o, --outdir <directory>] [--graph-aligner <minibwa|bwa>]";

pub struct Arguments {
    pub config_path: PathBuf,
    pub data_type: AlignmentMode,
    pub sequences: PathBuf,
    pub graph: PathBuf,
    pub graph_aligner: GraphAligner,
    pub kmer: u32,
    pub threads: usize,
    pub output_dir: PathBuf,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct HitsGenerationYaml {
    internal_length_cutoff: usize,
    path_limit_stretching: f64,
    path_limit_pressing: f64,
    max_path_in_chaining: usize,
    max_vertex_in_chaining: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DijkstraYaml {
    queue_limit: usize,
    iteration_limit: usize,
    updates_limit: usize,
    find_shortest_path: bool,
    restore_mapping: bool,
    penalty_ratio: f32,
    max_ed_proportion: i32,
    ed_lower_bound: i32,
    ed_upper_bound: i32,
    max_gs_states: Option<usize>,
    max_restorable_length: Option<i32>,
}

impl DijkstraYaml {
    fn params(&self) -> DijkstraParams {
        DijkstraParams {
            queue_limit: self.queue_limit,
            iteration_limit: self.iteration_limit,
            updates_limit: self.updates_limit,
            find_shortest_path: self.find_shortest_path,
            restore_mapping: self.restore_mapping,
            penalty_ratio: self.penalty_ratio,
            max_ed_proportion: self.max_ed_proportion,
            ed_lower_bound: self.ed_lower_bound,
            ed_upper_bound: self.ed_upper_bound,
        }
    }

    fn gap_closing(&self, run_dijkstra: bool) -> io::Result<GapClosingConfig> {
        if self.max_restorable_length.is_some() {
            return Err(invalid_config(
                "max_restorable_length belongs to ends_recovering",
            ));
        }
        let max_gs_states = self
            .max_gs_states
            .ok_or_else(|| invalid_config("missing gap_closing.max_gs_states"))?;
        Ok(GapClosingConfig {
            params: self.params(),
            run_dijkstra,
            max_gs_states,
        })
    }

    fn ends_closing(&self) -> io::Result<EndsClosingConfig> {
        if self.max_gs_states.is_some() {
            return Err(invalid_config("max_gs_states belongs to gap_closing"));
        }
        let max_restorable_length = self
            .max_restorable_length
            .ok_or_else(|| invalid_config("missing ends_recovering.max_restorable_length"))?;
        Ok(EndsClosingConfig {
            params: self.params(),
            max_restorable_length,
        })
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GAlignerYaml {
    output_format: String,
    run_dijkstra: bool,
    restore_ends: bool,
    hits_generation: HitsGenerationYaml,
    gap_closing: DijkstraYaml,
    ends_recovering: DijkstraYaml,
}

impl GAlignerYaml {
    fn into_config(self, args: &Arguments) -> io::Result<GAlignerConfig> {
        let hits = self.hits_generation;
        Ok(GAlignerConfig {
            k: args.kmer as i32,
            path_to_graphfile: args.graph.to_string_lossy().into_owned(),
            path_to_sequences: args.sequences.to_string_lossy().into_owned(),
            data_type: args.data_type,
            output_format: self.output_format,
            restore_ends: self.restore_ends,
            pb: PacbioProcessor {
                internal_length_cutoff: hits.internal_length_cutoff,
                path_limit_stretching: hits.path_limit_stretching,
                path_limit_pressing: hits.path_limit_pressing,
                max_path_in_dijkstra: hits.max_path_in_chaining,
                max_vertex_in_dijkstra: hits.max_vertex_in_chaining,
                ..PacbioProcessor::default()
            },
            gap_cfg: self.gap_closing.gap_closing(self.run_dijkstra)?,
            ends_cfg: self.ends_recovering.ends_closing()?,
        })
    }
}

pub struct LongReadsAligner<'a, 'n> {
    galigner: GAligner<'a>,
    threads: usize,
    mapping_printer_hub: MappingPrinterHub<'a, 'n>,
    aligned_reads: usize,
    processed_reads: usize,
}

impl<'a, 'n> LongReadsAligner<'a, 'n> {
    const READ_BUFFER_SIZE: usize = 50_000;

    pub fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        config: &GAlignerConfig,
        output_dir: &Path,
        threads: usize,
    ) -> io::Result<Self> {
        Self::with_aligner(
            graph,
            edge_namer,
            config,
            output_dir,
            threads,
            GraphAligner::default(),
        )
    }

    fn with_aligner(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        config: &GAlignerConfig,
        output_dir: &Path,
        threads: usize,
        graph_aligner: GraphAligner,
    ) -> io::Result<Self> {
        Ok(Self {
            galigner: GAligner::with_config_and_aligner(graph, config, graph_aligner)?,
            threads: threads.max(1),
            mapping_printer_hub: MappingPrinterHub::new(
                graph,
                edge_namer,
                output_dir,
                &config.output_format,
            )?,
            aligned_reads: 0,
            processed_reads: 0,
        })
    }

    pub fn run_aligner(mut self, sequences: &Path) -> io::Result<()> {
        let reader = FileReadStream::new(sequences, FileReadFlags::default())?;
        let mut read_stream = FixingWrapper::new(ReadStream::new(reader));
        let mut processed = 0;
        let mut buffer_no = 0;
        let mut reads = Vec::with_capacity(Self::READ_BUFFER_SIZE);
        while !read_stream.eof() {
            reads.clear();
            while reads.len() < Self::READ_BUFFER_SIZE && !read_stream.eof() {
                let mut read = SingleRead::default();
                read_stream.read(&mut read)?;
                reads.push(read);
            }
            eprintln!("Prepared batch {buffer_no} of {} reads.", reads.len());
            self.align_batch(&reads)?;
            buffer_no += 1;
            processed += reads.len();
            eprintln!("Processed {processed} reads");
        }
        self.mapping_printer_hub.close()
    }

    fn align_read(galigner: &GAligner<'_>, read: &SingleRead) -> OneReadMapping {
        galigner.get_read_alignment(read)
    }

    fn align_batch(&mut self, reads: &[SingleRead]) -> io::Result<()> {
        let mut step = 10;
        self.processed_reads = 0;
        self.aligned_reads = 0;
        let chunk_size = reads.len().div_ceil(self.threads).max(1);
        let galigner = &self.galigner;
        let mappings = thread::scope(|scope| {
            let workers: Vec<_> = reads
                .chunks(chunk_size)
                .map(|chunk| {
                    scope.spawn(move || {
                        chunk
                            .iter()
                            .map(|read| Self::align_read(galigner, read))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            workers
                .into_iter()
                .map(|worker| {
                    worker
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
                })
                .collect::<Vec<_>>()
        });

        for (read, mapping) in reads.iter().zip(mappings.into_iter().flatten()) {
            if !mapping.edge_paths.is_empty() {
                self.mapping_printer_hub.save_mapping(&mapping, read)?;
                self.aligned_reads += 1;
            }
            self.processed_reads += 1;
            let progress = self.processed_reads * 100 / reads.len();
            if progress >= step {
                eprintln!(
                    "Processed % reads: {progress}%, Aligned reads: {}% ({} out of {})",
                    self.aligned_reads * 100 / self.processed_reads,
                    self.aligned_reads,
                    self.processed_reads,
                );
                step += 10;
            }
        }
        Ok(())
    }
}

pub fn load_graph(
    saves_path: &Path,
    graph: &mut Graph,
    id_mapper: &mut IdMapper<String>,
) -> io::Result<()> {
    if saves_path.extension() == Some(OsStr::new("gfa")) {
        let mut reader = GfaReader::new(saves_path);
        reader.to_graph(graph, Some(id_mapper))?;
    } else {
        if !load(saves_path, graph)? {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty binary graph",
            ));
        }
        for edge in graph.edges() {
            let id = edge.int_id() as usize;
            id_mapper.map(id.to_string(), id);
        }
    }
    Ok(())
}

pub fn launch(config: &GAlignerConfig, args: &Arguments) -> io::Result<()> {
    args.graph_aligner.ensure_available()?;
    let mut graph = Graph::new(args.kmer);
    let mut id_mapper = IdMapper::default();
    load_graph(&args.graph, &mut graph, &mut id_mapper)?;
    let edge_namer = CanonicalEdgeHelper::new(&graph, map_naming_f(&id_mapper, None));
    eprintln!("Loaded graph with {} vertices", graph.size());

    let aligner = LongReadsAligner::with_aligner(
        &graph,
        &edge_namer,
        config,
        &args.output_dir,
        args.threads,
        args.graph_aligner,
    )?;
    eprintln!("Process reads from {}", args.sequences.display());
    aligner.run_aligner(&args.sequences)?;
    eprintln!(
        "Thank you for using SPAligner! Results can be found here: {}",
        args.output_dir.display(),
    );
    Ok(())
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Arguments>> {
    let mut config_path = None;
    let mut data_type = None;
    let mut sequences = None;
    let mut graph = None;
    let mut graph_aligner = GraphAligner::default();
    let mut kmer = None;
    let mut threads = 8;
    let mut output_dir = PathBuf::from("./spaligner_result");

    while let Some(argument) = args.next() {
        let mut value = || {
            args.next()
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    invalid_option(format!("missing value for {}", argument.to_string_lossy()))
                })
        };
        match argument.to_str() {
            Some("-h" | "--help") => return Ok(None),
            Some("-d" | "--datatype") => {
                let kind = value()?;
                data_type = Some(match kind.to_str() {
                    Some("nanopore") => AlignmentMode::Ont2D,
                    Some("pacbio") => AlignmentMode::PacBio,
                    _ => return Err(invalid_option("datatype must be nanopore or pacbio")),
                });
            }
            Some("-s" | "--sequences") => sequences = Some(PathBuf::from(value()?)),
            Some("-g" | "--graph") => graph = Some(PathBuf::from(value()?)),
            Some("--graph-aligner") => {
                graph_aligner = value()?
                    .to_str()
                    .ok_or_else(|| invalid_option("graph aligner must be UTF-8"))?
                    .parse()?;
            }
            Some("-k" | "--kmer") => {
                kmer = Some(
                    value()?
                        .to_str()
                        .and_then(|value| value.parse::<u32>().ok())
                        .filter(|&value| value > 0 && value <= i32::MAX as u32)
                        .ok_or_else(|| invalid_option("invalid k-mer size"))?,
                );
            }
            Some("-t" | "--threads") => {
                threads = value()?
                    .to_str()
                    .and_then(|value| value.parse::<usize>().ok())
                    .filter(|&value| value > 0)
                    .ok_or_else(|| invalid_option("invalid thread count"))?;
            }
            Some("-o" | "--outdir") => output_dir = PathBuf::from(value()?),
            Some(flag) if flag.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {flag}")));
            }
            _ if config_path.is_none() => config_path = Some(PathBuf::from(argument)),
            _ => return Err(invalid_option("expected one aligner configuration file")),
        }
    }

    Ok(Some(Arguments {
        config_path: config_path
            .ok_or_else(|| invalid_option("missing aligner configuration file"))?,
        data_type: data_type.ok_or_else(|| invalid_option("missing datatype"))?,
        sequences: sequences.ok_or_else(|| invalid_option("missing --sequences"))?,
        graph: graph.ok_or_else(|| invalid_option("missing --graph"))?,
        graph_aligner,
        kmer: kmer.ok_or_else(|| invalid_option("missing --kmer"))?,
        threads,
        output_dir,
    }))
}

pub fn run(args: Arguments) -> io::Result<()> {
    eprintln!("SPAligner: long sequence to graph alignment");
    eprintln!("Loading config from {}", args.config_path.display());
    let input = BufReader::new(File::open(&args.config_path)?);
    let yaml: GAlignerYaml =
        serde_yaml::from_reader(input).map_err(|error| invalid_config(error.to_string()))?;
    let config = yaml.into_config(&args)?;
    launch(&config, &args)
}

fn invalid_option(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

fn invalid_config(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}
