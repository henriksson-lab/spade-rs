// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::OsString,
    fs::File,
    io::{self, BufWriter, Write},
    path::PathBuf,
};

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::io::{graph::gfa_reader::GfaReader, reads::osequencestream::FastaWriter};

use super::fasta_reader::read_fasta;
use super::naive_edge_index::NaiveEdgeIndex;
use super::utils::Logger;

pub const USAGE: &str =
    "graph_exact_finder <input sequences> <graph.gfa> <k> (--nt | --aa) --output <output FASTA>";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Mode {
    Nt,
    Aa,
}

pub struct Arguments {
    pub sequence_file: PathBuf,
    pub graph_file: PathBuf,
    pub k: u32,
    pub output_file: PathBuf,
    pub mode: Mode,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Arguments>> {
    let mut positional = Vec::new();
    let mut mode = None;
    let mut output_file = None;
    while let Some(arg) = args.next() {
        let selected = match arg.to_str() {
            Some("--nt") => Some(Mode::Nt),
            Some("--aa") => Some(Mode::Aa),
            Some("-h" | "--help") => return Ok(None),
            Some("-o" | "--output") => {
                output_file = Some(
                    args.next()
                        .filter(|value| !value.is_empty())
                        .ok_or_else(|| invalid_option("missing value for --output"))?,
                );
                None
            }
            Some(flag) if flag.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {flag}")));
            }
            _ => {
                positional.push(arg);
                None
            }
        };
        if let Some(selected) = selected
            && mode.replace(selected).is_some()
        {
            return Err(invalid_option("choose one of --nt and --aa"));
        }
    }

    let [sequence_file, graph_file, k] = positional
        .try_into()
        .map_err(|_: Vec<OsString>| invalid_option("expected sequence file, graph file, and k"))?;
    let mode = mode.ok_or_else(|| invalid_option("missing sequence mode: --nt or --aa"))?;
    let k = k
        .to_str()
        .and_then(|value| value.parse::<u32>().ok())
        .filter(|&value| value >= if mode == Mode::Aa { 5 } else { 1 })
        .ok_or_else(|| invalid_option("invalid k-mer size for the selected mode"))?;
    let output_file = output_file.ok_or_else(|| invalid_option("missing --output"))?;
    Ok(Some(Arguments {
        sequence_file: PathBuf::from(sequence_file),
        graph_file: PathBuf::from(graph_file),
        k,
        output_file: PathBuf::from(output_file),
        mode,
    }))
}

pub fn run(args: Arguments) -> io::Result<()> {
    Logger::new(None, false)?.scoped(|| run_with_logger(args))
}

fn run_with_logger(args: Arguments) -> io::Result<()> {
    path_log!("Reading GFA graph");
    let mut graph = Graph::new(args.k);
    let mut gfa = GfaReader::new(&args.graph_file);
    gfa.to_graph(&mut graph, None)?;
    path_log!(
        "GFA segments: {}, links: {}",
        gfa.num_edges(),
        gfa.num_links()
    );
    path_log!("Graph loaded");
    path_log!("Edge index construction");
    let mut index = NaiveEdgeIndex::default();
    match args.mode {
        Mode::Nt => index.build_nt(&graph, args.k as usize),
        Mode::Aa => index.build_aa(&graph, ((args.k - 2) / 3) as usize),
    }
    path_log!("Index built");

    let mut output = BufWriter::new(File::create(&args.output_file)?);
    for (mut name, mut sequence) in read_fasta(&args.sequence_file)? {
        if sequence.contains(&b'X') {
            path_log!("Stop-codon found, skipping the sequence");
            continue;
        }
        sequence.retain(|&letter| letter != b'-');
        sequence.make_ascii_uppercase();
        path_log!("Checking >{}", String::from_utf8_lossy(&name));
        path_log!("{}", String::from_utf8_lossy(&sequence));
        if sequence.len() < index.k() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "query is shorter than the index seed",
            ));
        }
        let count = match args.mode {
            Mode::Nt => index.has_nt(&sequence, &graph),
            Mode::Aa => index.has_aa(&sequence, &graph),
        };
        path_log!("#{}", index.has_aa(&sequence, &graph));
        if count != 0 {
            name.extend_from_slice(format!("|COUNT={count}").as_bytes());
            FastaWriter::write_named(&mut output, &name, &sequence)?;
        }
    }
    output.flush()
}

fn invalid_option(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}
