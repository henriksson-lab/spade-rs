// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsString;
use std::fmt;
use std::fs::{File, create_dir_all};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::assembly_graph::{
    components::graph_component::GraphComponent,
    core::graph::{EdgeId, Graph},
};
use crate::common::io::{
    append_suffix,
    reads::{
        file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
        single_read::SingleRead,
    },
    utils::edge_namer::CanonicalEdgeHelper,
};
use crate::common::pipeline::{graph_pack::GraphPack, sequence_mapper_gp_api::mapper_instance};
use crate::common::sequence::{range::Range, rtseq::RtSeq};
use crate::common::toolchain::subgraph_utils::{ComponentExpander, write_component_with_dead_ends};
use crate::projects::spades_tools::{invalid_option, option_number, option_value};

use super::{
    load_mapping_graph_pack,
    stop_condon_finder::GraphPos,
    subgraph_extraction::{CdsSubgraphExtractor, PartialGenePathProcessor, rounded_product},
};

pub const USAGE: &str = "Usage: cds-subgraphs --graph GRAPH -k KMER -o OUTDIR --cds-len-est LENGTHS (--part-desc FILE | --part-seq FASTA) [-t THREADS] [--tmpdir DIR]";

pub enum Predictions {
    Descriptions(PathBuf),
    Fasta(PathBuf),
}

pub struct GraphConfig {
    pub k: u32,
    pub graph: PathBuf,
    pub tmpdir: PathBuf,
    pub outdir: PathBuf,
    pub predictions: Predictions,
    pub cds_length_estimates: PathBuf,
    pub nthreads: usize,
}

pub fn process_cmdline(
    mut args: impl Iterator<Item = OsString>,
) -> io::Result<Option<GraphConfig>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let (mut k, mut graph, mut tmpdir, mut outdir) = (None, None, None, None);
    let (mut descriptions, mut sequences, mut cds_length_estimates) = (None, None, None);
    let mut nthreads = available / 2 + 1;
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = Some(option_number(&mut args, "-k", 2..=RtSeq::MAX_SIZE as u32)?),
            Some("--graph") => graph = Some(option_value(&mut args, "--graph")?.into()),
            Some("--tmpdir") => tmpdir = Some(option_value(&mut args, "--tmpdir")?.into()),
            Some("-o" | "--output-folder") => {
                outdir = Some(PathBuf::from(option_value(&mut args, "--output-folder")?))
            }
            Some("--part-desc") => {
                descriptions = Some(option_value(&mut args, "--part-desc")?.into())
            }
            Some("--part-seq") => sequences = Some(option_value(&mut args, "--part-seq")?.into()),
            Some("--cds-len-est") => {
                cds_length_estimates = Some(option_value(&mut args, "--cds-len-est")?.into())
            }
            Some("-t" | "--threads") => {
                nthreads = option_number(&mut args, "--threads", 1_usize..)?.min(available)
            }
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    let predictions = match (descriptions, sequences) {
        (Some(path), None) => Predictions::Descriptions(path),
        (None, Some(path)) => Predictions::Fasta(path),
        _ => {
            return Err(invalid_option(
                "exactly one of --part-desc and --part-seq is required",
            ));
        }
    };
    let outdir = outdir.ok_or_else(|| invalid_option("--output-folder is required"))?;
    Ok(Some(GraphConfig {
        k: k.ok_or_else(|| invalid_option("-k is required"))?,
        graph: graph.ok_or_else(|| invalid_option("--graph is required"))?,
        tmpdir: tmpdir.unwrap_or_else(|| outdir.join("tmp")),
        outdir,
        predictions,
        cds_length_estimates: cds_length_estimates
            .ok_or_else(|| invalid_option("--cds-len-est is required"))?,
        nthreads,
    }))
}

#[derive(Debug)]
struct PartialGeneInfo {
    unitig_id: u64,
    range: Range,
    gene_id: String,
    forward: bool,
}

impl PartialGeneInfo {
    fn parse(line: &str) -> io::Result<Self> {
        let mut fields = line.split_whitespace();
        let invalid = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid partial gene description: {line}"),
            )
        };
        let unitig_id = fields
            .next()
            .and_then(|value| value.parse().ok())
            .ok_or_else(invalid)?;
        let start = fields
            .next()
            .and_then(|value| value.parse::<usize>().ok())
            .and_then(|start| start.checked_sub(1))
            .ok_or_else(invalid)?;
        let end = fields
            .next()
            .and_then(|value| value.parse::<usize>().ok())
            .filter(|&end| end > start)
            .ok_or_else(invalid)?;
        let gene_id = fields.next().ok_or_else(invalid)?.to_owned();
        let forward = match fields.next() {
            Some("+") => true,
            Some("-") => false,
            _ => return Err(invalid()),
        };
        Ok(Self {
            unitig_id,
            range: Range::new(start, end),
            gene_id,
            forward,
        })
    }
}

impl fmt::Display for PartialGeneInfo {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        let strand = if self.forward { "+" } else { "-" };
        write!(
            out,
            "Unitig id: {}; Range: [{}, {}]; Gene id: {}; Strand: {strand}",
            self.unitig_id,
            self.range.start_pos + 1,
            self.range.end_pos,
            self.gene_id
        )
    }
}

pub type GeneInitSeq = BTreeMap<String, Vec<Vec<u8>>>;

fn conjugate_range(graph: &Graph, edge: EdgeId, range: Range) -> Range {
    let length = graph.edge_length(edge);
    Range::new(length - range.end_pos, length - range.start_pos)
}

pub fn predictions_from_desc_file(graph: &Graph, file: &Path) -> io::Result<GeneInitSeq> {
    let mut predictions = GeneInitSeq::new();
    for line in BufReader::new(File::open(file)?).lines() {
        let info = PartialGeneInfo::parse(&line?)?;
        let mut edge = EdgeId::new(info.unitig_id);
        if !graph.contains_edge(edge) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unknown unitig {}", info.unitig_id),
            ));
        }
        let mut range = info.range;
        if range.size() <= graph.k() as usize
            || range.end_pos > graph.edge_nucls(edge).size()
            || (!info.forward && range.end_pos > graph.edge_length(edge))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "partial CDS range is outside the unitig or shorter than one (k+1)-mer: {info}"
                ),
            ));
        }
        if !info.forward {
            range = conjugate_range(graph, edge, range);
            edge = graph.conjugate_edge(edge);
        }
        let sequence = graph
            .edge_nucls(edge)
            .subseq(range.start_pos, range.end_pos)
            .str();
        predictions
            .entry(info.gene_id)
            .or_default()
            .push(sequence.into_bytes());
    }
    Ok(predictions)
}

pub fn cds_lengths_from_file(file: &Path) -> io::Result<BTreeMap<String, usize>> {
    let mut lengths = BTreeMap::new();
    for line in BufReader::new(File::open(file)?).lines() {
        let line = line?;
        let mut fields = line.split_whitespace();
        let gene = fields.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "missing gene name in CDS length estimates",
            )
        })?;
        let length = fields
            .next()
            .and_then(|length| length.parse::<f64>().ok())
            .filter(|length| length.is_finite() && *length >= 0.0)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid CDS length for {gene}"),
                )
            })?;
        lengths.insert(gene.to_owned(), rounded_product(3, length));
    }
    Ok(lengths)
}

fn gene_name_from_fasta(read: &SingleRead) -> String {
    let name = String::from_utf8_lossy(read.name());
    let comment = String::from_utf8_lossy(read.comment());
    name.split_whitespace()
        .nth(1)
        .or_else(|| comment.split_whitespace().next())
        .unwrap_or(&name)
        .to_owned()
}

pub fn predictions_from_fasta_file(file: &Path) -> io::Result<GeneInitSeq> {
    let mut predictions = GeneInitSeq::new();
    let mut reader = FileReadStream::new(file, FileReadFlags::default())?;
    let mut read = SingleRead::default();
    while !reader.eof() {
        reader.read(&mut read)?;
        predictions
            .entry(gene_name_from_fasta(&read))
            .or_default()
            .push(read.get_sequence_string().to_vec());
    }
    reader.close()?;
    Ok(predictions)
}

fn write_component(
    component: &GraphComponent<'_>,
    prefix: &Path,
    stop_codon_positions: &BTreeSet<GraphPos>,
    naming: &dyn Fn(&Graph, EdgeId) -> String,
) -> io::Result<()> {
    let graph = component.g();
    write_component_with_dead_ends(component, prefix, naming)?;
    let mut stops = BufWriter::new(File::create(append_suffix(prefix, ".stops"))?);
    let canonical = CanonicalEdgeHelper::new(graph, Box::new(naming));
    for &(edge, offset) in stop_codon_positions {
        if component.contains_edge(edge) {
            writeln!(
                stops,
                "{}\t{}",
                canonical.edge_orientation_string(edge, "\t"),
                offset + graph.k() as usize - 2,
            )?;
        } else {
            eprintln!(
                "Stop codon on {} at {offset} is outside the extracted component",
                naming(graph, edge)
            );
        }
    }
    stops.flush()
}

pub fn extract_cds_subgraphs(
    pack: &GraphPack,
    predictions: &GeneInitSeq,
    lengths: &BTreeMap<String, usize>,
    naming: &dyn Fn(&Graph, EdgeId) -> String,
    outdir: &Path,
) -> io::Result<()> {
    let graph = &pack.graph;
    let partial = PartialGenePathProcessor::new(graph, naming, 1.5);
    let mapper = mapper_instance(pack);
    let extractor = CdsSubgraphExtractor::new(graph, &mapper, &partial);
    let expander = ComponentExpander::new(graph);
    for (gene_id, sequences) in predictions {
        let &length = lengths.get(gene_id).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("missing CDS length estimate for {gene_id}"),
            )
        })?;
        let mut edges = BTreeSet::new();
        let mut stop_codon_positions = BTreeSet::new();
        for sequence in sequences {
            let component = extractor.process_partial_cds(
                sequence,
                length,
                &mut stop_codon_positions,
                200,
                0.5,
            )?;
            edges.extend(expander.expand(&component).edge_iter());
        }
        let component = expander.expand(&GraphComponent::from_edges(graph, edges, true, ""));
        if component.e_size() != 0 {
            write_component(
                &component,
                &outdir.join(gene_id),
                &stop_codon_positions,
                naming,
            )?;
        }
    }
    Ok(())
}

pub fn run(config: GraphConfig) -> io::Result<()> {
    if config.k < 2 {
        return Err(invalid_option("k-mer length is too small to locate codons"));
    }
    create_dir_all(&config.outdir)?;
    create_dir_all(&config.tmpdir)?;
    let (pack, labels) =
        load_mapping_graph_pack(config.k, &config.graph, &config.tmpdir, 0, config.nthreads)?;
    let predictions = match config.predictions {
        Predictions::Descriptions(path) => predictions_from_desc_file(&pack.graph, &path)?,
        Predictions::Fasta(path) => predictions_from_fasta_file(&path)?,
    };
    let lengths = cds_lengths_from_file(&config.cds_length_estimates)?;
    extract_cds_subgraphs(
        &pack,
        &predictions,
        &lengths,
        &*labels.edge_naming_f(),
        &config.outdir,
    )
}
