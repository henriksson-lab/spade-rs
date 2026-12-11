// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

//! Inspects the cursor caches emitted by PathRacer and can replay their HMM search.
//! The upstream archive has no event-path payload. Replaying a search requires
//! the original graph, query model and scoring options.

use std::{
    ffi::OsString,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use crate::{
    common::{
        assembly_graph::{core::graph::Graph, index::edge_position_index::PositionGraph},
        hmm::hmmfile::HmmerLogsumScope,
        io::{
            binary::bin_read,
            graph::gfa_reader::GfaReader,
            reads::osequencestream::{DEFAULT_WRAP_WIDTH, write_wrapped},
        },
    },
    projects::spades_tools::{invalid_option, option_number, option_value},
};

use super::{
    aa_cursor::AAGraphCursor,
    cached_aa_cursor::CachedAACursorContext,
    cached_cursor::CachedCursorContext,
    cursor::Cursor,
    debruijn_graph_cursor::DebruijnGraphCursor,
    hmm_path_info::HmmPathInfo,
    main::{PathracerConfig, configure_fees, run_search},
    pathracer_seq_fs::parse_hmm_file,
    utils::{Logger, format_decimal},
};

pub const USAGE: &str = "Usage: open_event_graph <archive> <original graph GFA> <k> (--nt | --aa) \
[--indel-rate <original rate>] [--inspect | --hmm <original HMM file> -o <output FASTA>]\n\
Use --query <name> with a multi-model HMM file. Replay options --global, --local, --length, \
--top, --max-insertion-length, --no-top-score-filter, and --no-fast-forward match PathRacer.";

#[derive(Clone, Copy, Eq, PartialEq)]
pub enum Mode {
    Nt,
    Aa,
}

pub struct Config {
    pub archive: PathBuf,
    pub graph: PathBuf,
    pub k: u32,
    pub mode: Mode,
    pub output: Option<PathBuf>,
    pub hmm: Option<PathBuf>,
    pub query: Option<Vec<u8>>,
    pub inspect: bool,
    pub search: PathracerConfig,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Config>> {
    let mut positional = Vec::new();
    let mut mode = None;
    let mut output = None;
    let mut hmm = None;
    let mut query = None;
    let mut inspect = false;
    let mut search = PathracerConfig {
        top: 100,
        ..PathracerConfig::default()
    };
    while let Some(arg) = args.next() {
        let option = arg.to_str().unwrap_or_default();
        match option {
            "-h" | "--help" => return Ok(None),
            "--nt" | "--aa" => {
                let selected = if option == "--nt" { Mode::Nt } else { Mode::Aa };
                if mode.replace(selected).is_some() {
                    return Err(invalid_option("choose one of --nt and --aa"));
                }
            }
            "-o" | "--output" => output = Some(option_value(&mut args, option)?.into()),
            "--hmm" => hmm = Some(option_value(&mut args, option)?.into()),
            "--query" => query = Some(option_value(&mut args, option)?.into_encoded_bytes()),
            "--inspect" => inspect = true,
            "--global" => search.local = false,
            "--local" => search.local = true,
            "-l" | "--length" => {
                search.minimal_match_length = option_number(&mut args, option, 0.0..)?
            }
            "-r" | "--indel-rate" => search.indel_rate = option_number(&mut args, option, 0.0..)?,
            "--top" => search.top = option_number(&mut args, option, ..)?,
            "--max-insertion-length" => {
                search.max_insertion_length = option_number(&mut args, option, ..)?
            }
            "--no-top-score-filter" => search.state_limits_coef = 100_500,
            "--no-fast-forward" => search.use_experimental_i_loop_processing = false,
            flag if flag.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {flag}")));
            }
            _ => positional.push(arg),
        }
    }
    let [archive, graph, k] = positional
        .try_into()
        .map_err(|_: Vec<OsString>| invalid_option("expected event archive, graph file, and k"))?;
    let k = k
        .to_str()
        .and_then(|value| value.parse::<u32>().ok())
        .ok_or_else(|| invalid_option("invalid k-mer size"))?;
    let mode = mode.ok_or_else(|| invalid_option("missing sequence mode: --nt or --aa"))?;
    if !inspect && (output.is_none() || hmm.is_none()) {
        return Err(invalid_option(
            "PathRacer archives store cursors only. Supply --inspect or both --hmm and --output to replay",
        ));
    }
    Ok(Some(Config {
        archive: archive.into(),
        graph: graph.into(),
        k,
        mode,
        output,
        hmm,
        query,
        inspect,
        search,
    }))
}

enum Archive {
    Nt(Vec<DebruijnGraphCursor>, CachedCursorContext),
    Aa(Vec<AAGraphCursor<DebruijnGraphCursor>>, CachedCursorContext),
    Frameshift(Vec<DebruijnGraphCursor>, CachedAACursorContext),
}

fn archive_error(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

impl Archive {
    fn read(path: &Path, mode: Mode, frameshift: bool) -> io::Result<Self> {
        let mut input = BufReader::new(File::open(path)?);
        let archive = match (mode, frameshift) {
            (Mode::Nt, _) => bin_read(&mut input).map(|(cursors, cache)| Self::Nt(cursors, cache)),
            (Mode::Aa, false) => {
                bin_read(&mut input).map(|(cursors, cache)| Self::Aa(cursors, cache))
            }
            (Mode::Aa, true) => {
                bin_read(&mut input).map(|(cursors, cache)| Self::Frameshift(cursors, cache))
            }
        }
        .map_err(|error| {
            archive_error(format!(
                "invalid PathRacer cursor archive {}: {error}",
                path.display()
            ))
        })?;
        if !input.fill_buf()?.is_empty() {
            return Err(archive_error(
                "unexpected data after the PathRacer cursor cache. Check the sequence mode and indel rate",
            ));
        }
        Ok(archive)
    }

    fn validate(&self, graph: &PositionGraph) -> io::Result<(usize, usize)> {
        let valid_base = |cursor: DebruijnGraphCursor| {
            !cursor.is_empty()
                && graph.contains_edge(cursor.edge())
                && cursor.position() < graph.edge_data(cursor.edge()).nucls().size()
        };
        let checked = match self {
            Self::Nt(cursors, cache) => (cursors.len() == cache.letters().len()
                && cursors
                    .iter()
                    .zip(cache.letters())
                    .all(|(&cursor, &letter)| {
                        valid_base(cursor) && cursor.letter(graph) == letter
                    }))
            .then_some((cursors.len(), cache.letters().len())),
            Self::Aa(cursors, cache) => (cursors.len() == cache.letters().len()
                && cursors
                    .iter()
                    .zip(cache.letters())
                    .all(|(&cursor, &letter)| {
                        cursor.mask() == 7
                            && cursor.triplet_cursors().into_iter().all(valid_base)
                            && cursor.letter(graph) == letter
                    }))
            .then_some((cursors.len(), cache.letters().len())),
            Self::Frameshift(cursors, cache) => (cursors.iter().copied().all(valid_base)
                && cache
                    .triplets()
                    .iter()
                    .zip(cache.letters())
                    .all(|(triplet, &letter)| {
                        let [Some(a), Some(b), Some(c)] =
                            triplet.map(|i| cursors.get(i as usize).copied())
                        else {
                            return false;
                        };
                        AAGraphCursor::new(a, b, c, 7).letter(graph) == letter
                    }))
            .then_some((cursors.len(), cache.letters().len())),
        };
        checked.ok_or_else(|| {
            archive_error(
                "PathRacer archive cursors do not match the supplied graph or sequence mode",
            )
        })
    }
}

fn write_paths(filename: &Path, results: &[HmmPathInfo]) -> io::Result<()> {
    let mut out = BufWriter::new(File::create(filename)?);
    for result in results {
        let edges = result
            .path
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        writeln!(
            out,
            ">Score={}|edges=[{edges}]|pos={}",
            format_decimal(result.score),
            result.pos
        )?;
        write_wrapped(&result.seq, &mut out, DEFAULT_WRAP_WIDTH)?;
    }
    out.flush()
}

pub fn open_event_graph(cfg: &Config) -> io::Result<()> {
    let mut graph = Graph::new(cfg.k);
    let mut gfa = GfaReader::new(&cfg.graph);
    let k = gfa.to_graph(&mut graph, None)?;
    if k != u32::MAX && k != cfg.k {
        return Err(invalid_option(format!(
            "graph has k={k}, expected k={}",
            cfg.k
        )));
    }
    let graph = graph.view().core();
    let archive = Archive::read(&cfg.archive, cfg.mode, cfg.search.indel_rate != 0.0)?;
    let (cursors, cached) = archive.validate(graph)?;
    if cfg.inspect {
        println!("Graph cursors: {cursors}\nCached cursors: {cached}\nStored event paths: 0");
        return Ok(());
    }

    let hmmfile = cfg
        .hmm
        .as_deref()
        .ok_or_else(|| invalid_option("replaying a cursor archive requires --hmm"))?;
    let output = cfg
        .output
        .as_deref()
        .ok_or_else(|| invalid_option("replaying a cursor archive requires --output"))?;
    let logsum = HmmerLogsumScope::new()?;
    logsum.scoped(|| {
        let models = parse_hmm_file(hmmfile)?;
        let hmm = if let Some(name) = &cfg.query {
            models
                .iter()
                .find(|hmm| hmm.name().to_bytes() == name.as_slice())
                .ok_or_else(|| invalid_option("query name not found in HMM file"))?
        } else {
            let [hmm] = models.as_slice() else {
                return Err(invalid_option("specify --query for a multi-model HMM file"));
            };
            hmm
        };
        if hmm.is_amino() != (cfg.mode == Mode::Aa) {
            return Err(invalid_option(
                "query HMM alphabet does not match the specified mode",
            ));
        }

        let logger = Logger::new(None, false)?;
        let results = logger.scoped(|| {
            let fees = configure_fees(hmm, &cfg.search)?;
            match archive {
                Archive::Nt(cursors, cache) => run_search(
                    &cache,
                    cache.cursors(),
                    &cursors,
                    graph,
                    CachedCursorContext::unpack_path,
                    &fees,
                    &cfg.search,
                    graph,
                    "",
                ),
                Archive::Aa(cursors, cache) => run_search(
                    &cache,
                    cache.cursors(),
                    &cursors,
                    graph,
                    CachedCursorContext::unpack_path,
                    &fees,
                    &cfg.search,
                    graph,
                    "",
                ),
                Archive::Frameshift(cursors, cache) => run_search(
                    &cache,
                    cache.cursors(),
                    &cursors,
                    graph,
                    |path, cursors| cache.unpack_path(path, cursors),
                    &fees,
                    &cfg.search,
                    graph,
                    "",
                ),
            }
        })?;
        write_paths(output, &results)
    })
}
