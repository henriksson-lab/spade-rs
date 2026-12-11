// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeSet, HashMap, HashSet},
    ffi::{CString, OsString},
    fmt::Display,
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    sync::Mutex,
    thread,
};

use crate::{
    common::{
        assembly_graph::{
            components::graph_component::GraphComponent,
            core::graph::{EdgeId, Graph, GraphView},
            index::edge_position_index::PositionGraph,
            paths::{
                bidirectional_path_io::bidirectional_path_output::{GfaPathWriter, Version},
                path_utils::merge_sequences_view,
            },
        },
        hmm::{
            hmmfile::{
                Alphabet, FastaFile, Hmm, HmmSequenceBuilder, HmmerLogsumScope, ScoreSystem,
            },
            hmmmatcher::{HmmMatcher, HmmerConfig, HmmerTableFormat},
        },
        io::{
            binary::{Serializer, bin_write},
            graph::gfa_reader::GfaReader,
            reads::osequencestream::{DEFAULT_WRAP_WIDTH, write_wrapped},
            utils::{edge_namer::map_naming_f, id_mapper::IdMapper},
        },
        visualization::visualization_utils::write_component,
    },
    projects::spades_tools::{invalid_option, option_number, option_value},
};

use super::{
    aa_cursor::make_aa_cursors,
    cached_aa_cursor::CachedAACursorContext,
    cached_cursor::CachedCursorContext,
    cursor::Cursor,
    cursor_conn_comps::{cursor_connected_components, fake_cursor_connected_components},
    cursor_neighborhood::neighborhood_from_cursors,
    debruijn_graph_cursor::DebruijnGraphCursor,
    fasta_reader::{FastaRecord, read_fasta},
    fees::{Fees, fees_from_hmm},
    find_best_path::find_best_path,
    hmm_path_info::{HmmPathInfo, unique_hmm_path_info},
    path_utils::{EdgeCursor, check_cursor_symmetry, check_path_continuity, to_nucl_path, to_path},
    pathracer_seq_fs::{
        PathAlnInfo, create_output_dir, get_overhangs, match_frames, parse_hmm_file,
        parse_hmmer_option, parse_values,
    },
    pathtree::{PathCursor, path2string},
    restricted_cursor::{
        make_optimized_restricted_cursor_context, make_optimized_restricted_cursors,
    },
    stack_limit::stack_limit,
    superpath_index::SuperpathIndex,
    utils::{
        Logger, NativeCursorHash, compress_alignment, cursor_vector_hash, format_decimal,
        int_max_binsearch,
    },
};

type GraphCursor = DebruijnGraphCursor;
type EdgeAlnInfo = Vec<(EdgeId, (i32, i32))>;
type EdgePaths = BTreeSet<Vec<EdgeId>>;
type GfaPaths = BTreeSet<(String, Vec<EdgeId>)>;

pub const USAGE: &str = "Usage: pathracer <query HMM or FASTA> <input GFA> -o <output directory>\n\
Query options: --hmm | --nt | --aa, --queries <names...>, --ignore-names\n\
Alignment options: --global | --local, --edges <names...>, -l <min length>, -r <indel rate>, \
--top <N>, --max-size <N>, -t <threads>, -m <GB>\n\
Seed options: --seed-edges | --seed-scaffolds | --seed-edges-scaffolds | \
--seed-exhaustive | --seed-edges-1-by-1 | --seed-scaffolds-1-by-1\n\
Output options: --quiet --debug --draw --rescore --annotate-graph --export-event-graph\n\
HMMER options: --acc --noali -E -T --domE --domT -incE -incT -incdomE -incdomT \
--cut_ga --cut_nc --cut_tc --max --F1 --F2 --F3\n\
Developer options: --parallel-components --max-insertion-length --expand-coef --expand-const \
--no-top-score-filter --no-fast-forward --known-sequences";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Mode {
    Hmm,
    Nucl,
    Aa,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SeedMode {
    Edges,
    Scaffolds,
    ScaffoldsOneByOne,
    EdgesOneByOne,
    EdgesScaffolds,
    Exhaustive,
}

pub struct PathracerConfig {
    pub load_from: PathBuf,
    pub hmmfile: PathBuf,
    pub output_dir: PathBuf,
    pub mode: Mode,
    pub seed_mode: SeedMode,
    pub threads: usize,
    pub top: usize,
    pub edges: Vec<Vec<u8>>,
    pub queries: Vec<Vec<u8>>,
    pub max_size: usize,
    pub debug: bool,
    pub draw: bool,
    pub rescore: bool,
    pub annotate_graph: bool,
    pub expand_coef: f64,
    pub expand_const: i32,
    pub state_limits_coef: usize,
    pub local: bool,
    pub parallel_component_processing: bool,
    pub memory: usize,
    pub use_experimental_i_loop_processing: bool,
    pub known_sequences: Option<PathBuf>,
    pub export_event_graph: bool,
    pub minimal_match_length: f64,
    pub max_insertion_length: usize,
    pub indel_rate: f64,
    pub quiet: bool,
    pub ignore_names: bool,
    pub hcfg: HmmerConfig,
}

impl Default for PathracerConfig {
    fn default() -> Self {
        Self {
            load_from: PathBuf::new(),
            hmmfile: PathBuf::new(),
            output_dir: PathBuf::new(),
            mode: Mode::Hmm,
            seed_mode: SeedMode::EdgesScaffolds,
            threads: 16,
            top: 10_000,
            edges: Vec::new(),
            queries: Vec::new(),
            max_size: usize::MAX,
            debug: false,
            draw: false,
            rescore: false,
            annotate_graph: true,
            expand_coef: 2.0,
            expand_const: 20,
            state_limits_coef: 1,
            local: false,
            parallel_component_processing: false,
            memory: 100,
            use_experimental_i_loop_processing: true,
            known_sequences: None,
            export_event_graph: false,
            minimal_match_length: 0.9,
            max_insertion_length: 30,
            indel_rate: 0.0,
            quiet: false,
            ignore_names: false,
            hcfg: HmmerConfig::default(),
        }
    }
}

pub fn process_cmdline(
    args: impl Iterator<Item = OsString>,
) -> io::Result<Option<PathracerConfig>> {
    let mut args = args.peekable();
    let mut cfg = PathracerConfig::default();
    while let Some(argument) = args.next() {
        let option = argument.to_str().unwrap_or_default();
        match option {
            "-h" | "--help" => return Ok(None),
            "--output" | "-o" => cfg.output_dir = option_value(&mut args, option)?.into(),
            "--global" => cfg.local = false,
            "--local" => cfg.local = true,
            "--length" | "-l" => cfg.minimal_match_length = option_number(&mut args, option, ..)?,
            "--indel-rate" | "-r" => cfg.indel_rate = option_number(&mut args, option, ..)?,
            "--top" => cfg.top = option_number(&mut args, option, ..)?,
            "--threads" | "-t" => cfg.threads = option_number(&mut args, option, 1..)?,
            "--memory" | "-m" => cfg.memory = option_number(&mut args, option, ..)?,
            "--max-size" => cfg.max_size = option_number(&mut args, option, ..)?,
            "--quiet" | "-q" => cfg.quiet = true,
            "--ignore-names" => cfg.ignore_names = true,
            "--hmm" => cfg.mode = Mode::Hmm,
            "--nt" => cfg.mode = Mode::Nucl,
            "--aa" => cfg.mode = Mode::Aa,
            "--queries" => cfg.queries.extend(parse_values(&mut args, option)?),
            "--edges" => cfg.edges.extend(parse_values(&mut args, option)?),
            "--seed-edges" => cfg.seed_mode = SeedMode::Edges,
            "--seed-scaffolds" => cfg.seed_mode = SeedMode::Scaffolds,
            "--seed-edges-scaffolds" => cfg.seed_mode = SeedMode::EdgesScaffolds,
            "--seed-exhaustive" => cfg.seed_mode = SeedMode::Exhaustive,
            "--seed-edges-1-by-1" => cfg.seed_mode = SeedMode::EdgesOneByOne,
            "--seed-scaffolds-1-by-1" => cfg.seed_mode = SeedMode::ScaffoldsOneByOne,
            "--debug" => cfg.debug = true,
            "--draw" => cfg.draw = true,
            "--rescore" => cfg.rescore = true,
            "--annotate-graph" => cfg.annotate_graph = true,
            "--parallel-components" => cfg.parallel_component_processing = true,
            "--max-insertion-length" => {
                cfg.max_insertion_length = option_number(&mut args, option, ..)?
            }
            "--expand-coef" => cfg.expand_coef = option_number(&mut args, option, ..)?,
            "--expand-const" => cfg.expand_const = option_number(&mut args, option, ..)?,
            "--no-top-score-filter" => cfg.state_limits_coef = 100_500,
            "--no-fast-forward" => cfg.use_experimental_i_loop_processing = false,
            "--known-sequences" => {
                cfg.known_sequences = Some(option_value(&mut args, option)?.into())
            }
            "--export-event-graph" => cfg.export_event_graph = true,
            _ if parse_hmmer_option(&mut cfg.hcfg, option, &mut args)? => {}
            _ if argument.as_encoded_bytes().starts_with(b"-") => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ if cfg.hmmfile.as_os_str().is_empty() => cfg.hmmfile = argument.into(),
            _ if cfg.load_from.as_os_str().is_empty() => cfg.load_from = argument.into(),
            _ => {
                return Err(invalid_option(format!(
                    "unexpected argument {}",
                    argument.to_string_lossy()
                )));
            }
        }
    }
    if [&cfg.hmmfile, &cfg.load_from, &cfg.output_dir]
        .iter()
        .any(|path| path.as_os_str().is_empty())
    {
        return Err(invalid_option(
            "input query, input graph and output directory are required",
        ));
    }
    Ok(Some(cfg))
}

fn draw_component(
    graph: &Graph,
    edges: &BTreeSet<EdgeId>,
    output_dir: &Path,
    name: &str,
    matches: &BTreeSet<EdgeId>,
) -> io::Result<()> {
    let component = GraphComponent::from_edges(graph, edges, true, name);
    write_component(
        &component,
        &output_dir.join(format!("{name}.dot")),
        |edge| {
            if matches.contains(&edge) {
                "green"
            } else {
                "black"
            }
            .into()
        },
        None,
    )
}

fn score_sequences<'a>(
    records: impl IntoIterator<Item = FastaRecord>,
    hmm: &'a Hmm,
    cfg: &PathracerConfig,
) -> io::Result<HmmMatcher<'a>> {
    let mut matcher = HmmMatcher::new_for_pathracer(hmm, &cfg.hcfg)?;
    for (name, seq) in records {
        if seq.len() < 20 {
            continue;
        }
        if hmm.is_amino() {
            match_frames(&mut matcher, &String::from_utf8_lossy(&name), &seq)?;
        } else {
            matcher.match_sequence(&CString::new(name)?, &CString::new(seq)?, None)?;
        }
    }
    matcher.summarize()?;
    Ok(matcher)
}

fn path_to_string(path: &[EdgeId], graph: GraphView<'_>) -> Vec<u8> {
    let Some((&first, rest)) = path.split_first() else {
        return Vec::new();
    };
    let k = graph.k() as usize;
    let mut seq = graph.edge_nucls(first).str().into_bytes();
    for &edge in rest {
        let nucls = graph.edge_nucls(edge).str();
        assert_eq!(&seq[seq.len() - k..], &nucls.as_bytes()[..k]);
        seq.extend_from_slice(&nucls.as_bytes()[k..]);
    }
    seq
}

fn matched_paths<P: AsRef<[EdgeId]>>(
    paths: &[P],
    graph: GraphView<'_>,
    hmm: &Hmm,
    cfg: &PathracerConfig,
) -> io::Result<PathAlnInfo> {
    let records = paths.iter().enumerate().map(|(i, path)| {
        (
            i.to_string().into_bytes(),
            path_to_string(path.as_ref(), graph),
        )
    });
    let mut matcher = score_sequences(records, hmm, cfg)?;
    let matched = get_overhangs(&matcher, |i| path_length(graph, paths[i].as_ref()), hmm)?;
    path_log!("{} matched edges found", matched.len());
    if !matched.is_empty() && cfg.debug {
        matcher.write_debug_stdout()?;
    }
    Ok(matched)
}

fn path_length(graph: GraphView<'_>, path: &[EdgeId]) -> usize {
    if path.is_empty() {
        return 0;
    }
    path.iter()
        .map(|&edge| graph.edge_length(edge))
        .sum::<usize>()
        + graph.k() as usize
}

fn path_alignments_to_edge_alignments<P: AsRef<[EdgeId]>>(
    matched: &PathAlnInfo,
    paths: &[P],
    graph: GraphView<'_>,
) -> EdgeAlnInfo {
    let mut result = Vec::new();
    let k = graph.k() as usize;
    for &(id, (left, right)) in matched {
        let path = paths[id].as_ref();
        let path_len = path_length(graph, path);
        let mut position = 0;
        for &edge in path {
            let edge_len = graph.edge_length(edge) + k;
            let left = left + position as i32;
            let right = right + (path_len - position - edge_len) as i32;
            if -left < edge_len as i32 && -right < edge_len as i32 {
                result.push((edge, (left, right)));
            }
            position += graph.edge_length(edge);
        }
        assert_eq!(position + k, path_len);
    }
    result
}

fn parse_fasta_file(filename: &Path, mode: Mode, ignore_name: bool) -> io::Result<Vec<Hmm>> {
    let alphabet = if mode == Mode::Nucl {
        Alphabet::Dna
    } else {
        Alphabet::Amino
    };
    let builder = HmmSequenceBuilder::new_for_pathracer(alphabet, ScoreSystem::Default, 0.1, 0.4)?;
    let mut file = FastaFile::open(filename)?;
    let mut models = Vec::new();
    while let Some(mut seq) = file.read(&builder)? {
        path_log!(
            "Converting {}, len: {}",
            seq.name().to_string_lossy(),
            seq.length()
        );
        if ignore_name {
            seq.set_name(&CString::new(models.len().to_string())?)?;
        }
        models.push(builder.from_sequence(&mut seq)?);
    }
    Ok(models)
}

fn edgepath2str(path: &[EdgeId], mapping: &IdMapper<String>) -> String {
    path.iter()
        .map(|id| mapping[id.int_id() as usize].as_str())
        .collect::<Vec<_>>()
        .join("_")
}

fn edges_to_sequences(
    entries: &[Vec<EdgeId>],
    graph: GraphView<'_>,
    mapping: &IdMapper<String>,
) -> Vec<FastaRecord> {
    let mut records: Vec<_> = entries
        .iter()
        .map(|path| {
            (
                edgepath2str(path, mapping).into_bytes(),
                merge_sequences_view(graph, path).str().into_bytes(),
            )
        })
        .collect();
    records.sort_unstable();
    records
}

fn super_path_info(
    path: &[EdgeId],
    index: &SuperpathIndex<EdgeId>,
    mapping: &IdMapper<String>,
) -> String {
    index
        .query(path)
        .into_iter()
        .map(|(id, start)| {
            format!(
                "{}:{id}/{start}",
                edgepath2str(index.get(id).expect("known scaffold path"), mapping)
            )
        })
        .collect::<Vec<_>>()
        .join(",")
}

fn export_edges(
    entries: &[Vec<EdgeId>],
    graph: GraphView<'_>,
    scaffold_paths: &SuperpathIndex<EdgeId>,
    filename: &Path,
    mapping: &IdMapper<String>,
) -> io::Result<()> {
    if entries.is_empty() {
        return Ok(());
    }
    let mut output = BufWriter::new(File::create(filename)?);
    for path in entries {
        let id = edgepath2str(path, mapping);
        let info = super_path_info(path, scaffold_paths, mapping);
        writeln!(output, ">{id}|ScaffoldSuperpaths={info}")?;
        write_wrapped(
            merge_sequences_view(graph, path).str().as_bytes(),
            &mut output,
            DEFAULT_WRAP_WIDTH,
        )?;
    }
    output.flush()
}

fn conjugate_path(path: &[EdgeId], graph: &PositionGraph) -> Vec<EdgeId> {
    path.iter()
        .rev()
        .map(|&edge| graph.conjugate_edge(edge))
        .collect()
}

fn save_results(
    hmm: &Hmm,
    cfg: &PathracerConfig,
    results: &[HmmPathInfo],
    scaffold_paths: &SuperpathIndex<EdgeId>,
    mapping: &IdMapper<String>,
) -> io::Result<()> {
    path_log!("Total {} resultant paths extracted", results.len());
    if results.is_empty() {
        return Ok(());
    }
    let name = hmm.name().to_string_lossy();
    let mut output_seq = BufWriter::new(File::create(
        cfg.output_dir.join(format!("{name}.seqs.fa")),
    )?);
    let mut output_nuc = hmm
        .is_amino()
        .then(|| File::create(cfg.output_dir.join(format!("{name}.nucs.fa"))))
        .transpose()?
        .map(BufWriter::new);

    for result in results {
        if result.seq.is_empty() {
            continue;
        }
        let scaffold = super_path_info(&result.path, scaffold_paths, mapping);
        let component = match result
            .label
            .parse::<usize>()
            .ok()
            .and_then(|id| scaffold_paths.get(id))
        {
            Some(path) => {
                let ids = path
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(", ");
                format!("[{ids}]:{}", result.label)
            }
            None => result.label.clone(),
        };
        let path_id = edgepath2str(&result.path, mapping);
        let header = format!(
            ">Score={}|Edges={path_id}|Position={}|Alignment={}|ScaffoldSuperpaths={scaffold}|OriginScaffoldPath={component}",
            format_decimal(result.score),
            result.pos,
            result.alignment,
        );
        writeln!(output_seq, "{header}")?;
        write_wrapped(&result.seq, &mut output_seq, DEFAULT_WRAP_WIDTH)?;
        if let Some(output) = output_nuc.as_mut() {
            writeln!(output, "{header}")?;
            write_wrapped(&result.nuc_seq, output, DEFAULT_WRAP_WIDTH)?;
        }
    }
    output_seq.flush()?;
    if let Some(mut output) = output_nuc {
        output.flush()?;
    }
    Ok(())
}

fn rescore(
    hmm: &Hmm,
    graph: GraphView<'_>,
    cfg: &PathracerConfig,
    results: &[HmmPathInfo],
    scaffold_paths: &SuperpathIndex<EdgeId>,
    mapping: &IdMapper<String>,
) -> io::Result<()> {
    let mut path_scores = HashMap::new();
    for result in results {
        if !result.path.is_empty() {
            path_scores
                .entry(result.path.clone())
                .or_insert(result.score);
        }
    }
    path_log!("Total {} local paths to rescore", path_scores.len());
    let mut ordered: Vec<_> = path_scores.keys().cloned().collect();
    ordered.sort_unstable_by(|left, right| {
        path_scores[right]
            .total_cmp(&path_scores[left])
            .then_with(|| left.cmp(right))
    });
    let name = hmm.name().to_string_lossy();
    export_edges(
        &ordered,
        graph,
        scaffold_paths,
        &cfg.output_dir.join(format!("{name}.edges.fa")),
        mapping,
    )?;
    if cfg.rescore {
        path_log!("Rescore edges using HMMER");
        let mut matcher = score_sequences(edges_to_sequences(&ordered, graph, mapping), hmm, cfg)?;
        path_log!("Edges rescored, output");
        for (suffix, format) in [
            ("tblout", HmmerTableFormat::Targets),
            ("domtblout", HmmerTableFormat::Domains),
            ("pfamtblout", HmmerTableFormat::Xfam),
        ] {
            matcher.write_tabular(&cfg.output_dir.join(format!("{name}.{suffix}")), format)?;
        }
    }
    Ok(())
}

fn conn_comps_from_edges_matches(
    matched: &EdgeAlnInfo,
    graph: &PositionGraph,
    cfg: &PathracerConfig,
) -> Vec<Vec<GraphCursor>> {
    let (mut left_queries, mut right_queries) = (Vec::new(), Vec::new());
    let mut cursors = HashSet::new();
    let k = graph.master().k() as usize;
    for &(edge, (left, right)) in matched {
        let left = left + cfg.expand_const;
        let right = right + cfg.expand_const;
        let len = graph.edge_length(edge) + k;
        if left > 0 {
            let limit = (f64::from(left) * cfg.expand_coef) as usize;
            left_queries.extend(
                GraphCursor::get_cursors(graph, edge, 0)
                    .into_iter()
                    .map(|cursor| (cursor, limit)),
            );
        }
        if right > 0 {
            let limit = (f64::from(right) * cfg.expand_coef) as usize;
            right_queries.extend(
                GraphCursor::get_cursors(graph, edge, len - 1)
                    .into_iter()
                    .map(|cursor| (cursor, limit)),
            );
        }
        for i in (-left.min(0)) as usize..len.saturating_sub((-right.min(0)) as usize) {
            cursors.extend(GraphCursor::get_cursors(graph, edge, i));
        }
    }

    path_log!("Getting leftside neighbourhoods");
    let left = neighborhood_from_cursors(&left_queries, graph, false);
    path_log!("Getting rightside neighbourhoods");
    let right = neighborhood_from_cursors(&right_queries, graph, true);
    path_log!("Exporting cursors");
    cursors.extend(left);
    cursors.extend(right);
    let mut cursors: Vec<_> = cursors.into_iter().collect();
    cursors.sort_unstable();
    let mut components = if cfg.parallel_component_processing {
        cursor_connected_components(&cursors, graph)
    } else {
        fake_cursor_connected_components(&cursors, graph)
    };
    components.sort_by_key(|component| std::cmp::Reverse(component.len()));
    components
}

pub(super) fn run_search<C, G, P>(
    cached_context: &C::Context,
    cached_cursors: Vec<C>,
    cursors: &[G],
    context: &G::Context,
    unpack_path: impl Fn(&[C], &[G]) -> Vec<P>,
    fees: &Fees,
    cfg: &PathracerConfig,
    graph: &PositionGraph,
    component_name: &str,
) -> io::Result<Vec<HmmPathInfo>>
where
    C: PathCursor + Display,
    C::Context: Serializer,
    G: Cursor + Serializer + NativeCursorHash,
    P: PathCursor<Context = G::Context>,
    P::Nucleotide: EdgeCursor<EdgeId = EdgeId, Context = G::Context>,
{
    if cfg!(debug_assertions)
        && cached_cursors
            .iter()
            .any(|&cursor| !check_cursor_symmetry(cursor, cached_context))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "PathRacer cursor cache contains asymmetric links",
        ));
    }
    let result = find_best_path(fees, &cached_cursors, cached_context);
    path_log!("Collapsing event graph");
    let collapsed = result.pathlink_mutable().collapse_all();
    path_log!("{collapsed} event graph vertices modified");
    if collapsed != 0 {
        return Err(io::Error::other(
            "PathRacer search produced uncollapsed event vertices",
        ));
    }
    path_log!("Event graph depth {}", result.pathlink().max_prefix_size());

    if let Some(filename) = &cfg.known_sequences {
        for (name, seq) in read_fasta(filename)? {
            let name = String::from_utf8_lossy(&name);
            let has_sequence = |bases| result.pathlink().has_sequence(bases, cached_context) != 0;
            if has_sequence(&seq) {
                path_log!("Sequence {name} found");
            } else {
                let max_prefix_size =
                    int_max_binsearch(|len| has_sequence(&seq[..len]), 0, seq.len() + 1);
                let max_suffix_size = int_max_binsearch(
                    |len| has_sequence(&seq[seq.len() - len..]),
                    0,
                    seq.len() + 1,
                );
                let max_infix_size = int_max_binsearch(
                    |len| {
                        let start = (seq.len() - len) / 2;
                        has_sequence(&seq[start..start + len])
                    },
                    0,
                    seq.len() + 1,
                );
                path_log!(
                    "Sequence {name} not found, max prefix {max_prefix_size}, max suffix {max_suffix_size} max infix {max_infix_size} over {}",
                    seq.len()
                );
            }
        }
    }

    if cfg.export_event_graph {
        let hash = cursor_vector_hash(cursors);
        let width = 2 * size_of::<usize>();
        let filename = cfg.output_dir.join(format!(
            "event_graph_{}_component_{hash:0width$x}_size_{}.bin",
            fees.name,
            cursors.len(),
        ));
        let mut output = BufWriter::new(File::create(filename)?);
        bin_write(&mut output, &cursors.len())?;
        for cursor in cursors {
            cursor.write(&mut output)?;
        }
        cached_context.write(&mut output)?;
        output.flush()?;
        path_log!("Event graph exported");
    }

    path_log!("Extracting top paths");
    let top_paths = result.top_k(cached_context, cfg.top, 0.0);
    path_log!("Total {} paths extracted", top_paths.len());
    let x_as_m = fees.is_proteomic();
    if !top_paths.is_empty() {
        path_log!(
            "Best score in the current component: {}",
            result.best_score()
        );
        path_log!("Best sequence in the current component");
        path_log!(
            "{}",
            String::from_utf8_lossy(&top_paths.str(0, cached_context))
        );
        path_log!(
            "Alignment: {}",
            compress_alignment(&top_paths.alignment(0, fees, cached_context), x_as_m)
        );
    }

    let mut local_results = Vec::new();
    let mut extracted_paths = HashSet::new();
    for annotated in top_paths {
        let seq = annotated.str(cached_context);
        if seq.len() < fees.minimal_match_length {
            continue;
        }
        let unpacked = unpack_path(&annotated.path, cursors);
        let alignment = compress_alignment(&annotated.alignment(fees, cached_context), x_as_m);
        let nucl_path = to_nucl_path(&unpacked, context);
        let nucl_seq = path2string(&nucl_path, context);
        let edge_path = to_path(&nucl_path);
        if !check_path_continuity(&nucl_path, context) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "PathRacer path is discontinuous in the supplied graph",
            ));
        }
        let mut info = HmmPathInfo::new(
            fees.name.clone(),
            annotated.score,
            seq,
            nucl_seq,
            edge_path,
            alignment,
            component_name.into(),
            nucl_path[0].position(),
        );
        info.trim_first_edges(graph);
        if extracted_paths.insert((info.path.clone(), info.pos, info.nuc_seq.len())) {
            local_results.push(info);
        }
    }
    Ok(local_results)
}

fn process_component(
    graph: &PositionGraph,
    component: &[GraphCursor],
    fees: &Fees,
    cfg: &PathracerConfig,
    name: &str,
) -> io::Result<Vec<HmmPathInfo>> {
    if component.is_empty() {
        return Ok(Vec::new());
    }
    path_log!("Component size {}", component.len());
    if component.len() > cfg.max_size {
        path_log!("The component is too large, skipping");
        return Ok(Vec::new());
    }
    let edges: HashSet<_> = component.iter().map(|cursor| cursor.edge()).collect();
    path_log!("# edges in the component: {}", edges.len());
    path_log!("Running path search");
    let component_set = component.iter().copied().collect();
    let context = make_optimized_restricted_cursor_context(&component_set, graph);
    let restricted = make_optimized_restricted_cursors(component);
    if fees.is_proteomic() && cfg.indel_rate == 0.0 {
        let aa = make_aa_cursors(&restricted, &context);
        let cached = CachedCursorContext::new(&aa, &context);
        run_search(
            &cached,
            cached.cursors(),
            &aa,
            &context,
            CachedCursorContext::unpack_path,
            fees,
            cfg,
            graph,
            name,
        )
    } else if fees.is_proteomic() {
        let cached = CachedAACursorContext::new(&restricted, &context);
        run_search(
            &cached,
            cached.cursors(),
            &restricted,
            &context,
            |path, cursors| cached.unpack_path(path, cursors),
            fees,
            cfg,
            graph,
            name,
        )
    } else {
        let cached = CachedCursorContext::new(&restricted, &context);
        run_search(
            &cached,
            cached.cursors(),
            &restricted,
            &context,
            CachedCursorContext::unpack_path,
            fees,
            cfg,
            graph,
            name,
        )
    }
}

fn seed_components<P: AsRef<[EdgeId]>>(
    paths: &[P],
    graph: GraphView<'_>,
    hmm: &Hmm,
    cfg: &PathracerConfig,
) -> io::Result<Vec<Vec<GraphCursor>>> {
    let matches = matched_paths(paths, graph, hmm, cfg)?;
    let matched_edges = path_alignments_to_edge_alignments(&matches, paths, graph);
    Ok(conn_comps_from_edges_matches(
        &matched_edges,
        graph.core(),
        cfg,
    ))
}

struct ComponentDrawing {
    name: String,
    matches: BTreeSet<EdgeId>,
    paths: EdgePaths,
}

pub(super) fn configure_fees(hmm: &Hmm, cfg: &PathracerConfig) -> io::Result<Fees> {
    let mut fees = fees_from_hmm(hmm, 0.0)?;
    fees.state_limits.l25 = 1_000_000 * cfg.state_limits_coef;
    fees.state_limits.l100 = 50_000 * cfg.state_limits_coef;
    fees.state_limits.l500 = 10_000 * cfg.state_limits_coef;
    let min_length =
        if cfg.local && cfg.minimal_match_length > 0.75 && cfg.minimal_match_length <= 1.0 {
            0.1
        } else {
            cfg.minimal_match_length
        };
    fees.minimal_match_length = if min_length <= 1.0 {
        (min_length * fees.m as f64) as usize
    } else {
        min_length as usize
    };
    fees.max_insertion_length = cfg.max_insertion_length;
    fees.local = cfg.local;
    fees.use_experimental_i_loop_processing = cfg.use_experimental_i_loop_processing;
    fees.frame_shift_cost = fees.all_matches_score() / fees.m as f64 / cfg.indel_rate / 3.0;
    if cfg.indel_rate > 0.0 && fees.minimal_match_length != 0 {
        path_log!(
            "Current depth filter does not support frame shifts. Minimal match length will be set to 0"
        );
        fees.minimal_match_length = 0;
    }
    Ok(fees)
}

fn trace_hmm(
    hmm: &Hmm,
    graph: GraphView<'_>,
    edges: &[EdgeId],
    scaffold_paths: &SuperpathIndex<EdgeId>,
    cfg: &PathracerConfig,
) -> io::Result<(Vec<HmmPathInfo>, Vec<ComponentDrawing>)> {
    let name = hmm.name().to_string_lossy();
    path_log!("Query:         {name}  [M={}]", hmm.length());
    if let Some(acc) = hmm.acc() {
        path_log!("Accession:     {}", acc.to_string_lossy());
    }
    if let Some(desc) = hmm.desc() {
        path_log!("Description:   {}", desc.to_string_lossy());
    }

    let fees = configure_fees(hmm, cfg)?;
    path_log!(
        "HMM consensus: {}",
        String::from_utf8_lossy(&fees.consensus)
    );
    path_log!(
        "HMM {name} has {} positive-score I-loops over {}",
        fees.count_negative_loops(),
        fees.ins.len()
    );
    path_log!(
        "All-matches consensus sequence score: {}",
        fees.all_matches_score()
    );
    path_log!("Empty sequence score: {}", fees.empty_sequence_score());

    let mut components = Vec::new();
    match cfg.seed_mode {
        SeedMode::ScaffoldsOneByOne => {
            for (id, path) in scaffold_paths.iter().enumerate() {
                components.extend(
                    seed_components(&[path], graph, hmm, cfg)?
                        .into_iter()
                        .map(|component| (id.to_string(), component)),
                );
            }
        }
        SeedMode::EdgesOneByOne => {
            for edge in edges {
                components.extend(
                    seed_components(&[std::slice::from_ref(edge)], graph, hmm, cfg)?
                        .into_iter()
                        .map(|component| (format!("edge_{}", edge.int_id()), component)),
                );
            }
        }
        SeedMode::Edges | SeedMode::Scaffolds | SeedMode::EdgesScaffolds => {
            let mut paths = Vec::new();
            if cfg.seed_mode != SeedMode::Scaffolds {
                paths.extend(edges.iter().map(std::slice::from_ref));
            }
            if cfg.seed_mode != SeedMode::Edges {
                paths.extend(scaffold_paths.iter());
            }
            components.extend(
                seed_components(&paths, graph, hmm, cfg)?
                    .into_iter()
                    .map(|component| (String::new(), component)),
            );
        }
        SeedMode::Exhaustive => {
            let mut cursors = Vec::new();
            for edge in graph.edges() {
                for i in 0..graph.edge_length(edge) + graph.k() as usize {
                    cursors.extend(GraphCursor::get_cursors(graph.core(), edge, i));
                }
            }
            if !cursors.is_empty() {
                components.push((String::new(), cursors));
            }
        }
    }
    if components.is_empty() {
        path_log!("No components to process!");
        return Ok((Vec::new(), Vec::new()));
    }
    path_log!("The number of connected components: {}", components.len());
    path_log!(
        "Connected component sizes: {:?}",
        components
            .iter()
            .map(|(_, component)| component.len())
            .collect::<Vec<_>>()
    );

    let mut results = Vec::new();
    let mut drawings = Vec::new();
    for (name, cursors) in components {
        let local = process_component(graph.core(), &cursors, &fees, cfg, &name)?;
        let paths: EdgePaths = local.iter().map(|info| info.path.clone()).collect();
        path_log!("Total {} unique edge paths extracted", paths.len());
        results.extend(local);
        if cfg.draw {
            let hash = cursor_vector_hash(&cursors);
            let width = 2 * size_of::<usize>();
            let matches = cursors.iter().map(|cursor| cursor.edge()).collect();
            drawings.push(ComponentDrawing {
                name: format!("{name}{hash:0width$x}"),
                matches,
                paths,
            });
        }
    }
    Ok((results, drawings))
}

fn hmm_main(
    cfg: &PathracerConfig,
    graph: &Graph,
    edges: &[EdgeId],
    scaffold_paths: &SuperpathIndex<EdgeId>,
    mapping: &IdMapper<String>,
    logger: &std::sync::Arc<Logger>,
    logsum: &HmmerLogsumScope,
) -> io::Result<(EdgePaths, GfaPaths)> {
    let mut hmms = if cfg.mode == Mode::Hmm {
        parse_hmm_file(&cfg.hmmfile)?
    } else {
        parse_fasta_file(&cfg.hmmfile, cfg.mode, cfg.ignore_names)?
    };
    let queries: HashSet<_> = cfg.queries.iter().map(Vec::as_slice).collect();
    hmms.retain(|hmm| queries.is_empty() || queries.contains(hmm.name().to_bytes()));
    let chunk_size = hmms.len().div_ceil(cfg.threads.max(1)).max(1);
    let view = graph.view();
    let output_lock = Mutex::new(());
    let (to_rescore, gfa_paths, drawings) = thread::scope(|scope| {
        let workers: Vec<_> = hmms
            .chunks_mut(chunk_size)
            .map(|models| {
                let output_lock = &output_lock;
                scope.spawn(move || {
                    logsum.scoped(|| {
                        logger.scoped(|| {
                            let mut to_rescore = EdgePaths::new();
                            let mut gfa_paths = GfaPaths::new();
                            let mut drawings = Vec::new();
                            for hmm in models {
                                let (mut results, picture_info) =
                                    trace_hmm(hmm, view, edges, scaffold_paths, cfg)?;
                                if !picture_info.is_empty() {
                                    drawings.push(picture_info);
                                }
                                results.sort_by(HmmPathInfo::compare);
                                unique_hmm_path_info(&mut results, scaffold_paths);
                                {
                                    let _guard = output_lock
                                        .lock()
                                        .unwrap_or_else(|error| error.into_inner());
                                    save_results(hmm, cfg, &results, scaffold_paths, mapping)?;
                                }
                                if cfg.annotate_graph {
                                    for (i, result) in results.iter().enumerate() {
                                        gfa_paths.insert((
                                            format!(
                                                "{}_{i}_score_{:.6}",
                                                hmm.name().to_string_lossy(),
                                                result.score
                                            ),
                                            result.path.clone(),
                                        ));
                                    }
                                }
                                {
                                    let _guard = output_lock
                                        .lock()
                                        .unwrap_or_else(|error| error.into_inner());
                                    rescore(hmm, view, cfg, &results, scaffold_paths, mapping)?;
                                }
                                to_rescore.extend(results.into_iter().map(|result| result.path));
                            }
                            Ok::<_, io::Error>((to_rescore, gfa_paths, drawings))
                        })
                    })
                })
            })
            .collect();

        let mut to_rescore = EdgePaths::new();
        let mut gfa_paths = GfaPaths::new();
        let mut drawings = Vec::new();
        for worker in workers {
            let (edges, paths, picture_info) = worker
                .join()
                .map_err(|_| io::Error::other("PathRacer worker panicked"))??;
            to_rescore.extend(edges);
            gfa_paths.extend(paths);
            drawings.extend(picture_info);
        }
        Ok::<_, io::Error>((to_rescore, gfa_paths, drawings))
    })?;

    if cfg.draw {
        // Source draws each result in the induced graph of the selected input edges.
        let edges = edges.iter().copied().collect();
        for model_drawings in drawings {
            let matches = model_drawings
                .iter()
                .flat_map(|draw| draw.matches.iter().copied())
                .collect();
            for draw in model_drawings {
                draw_component(graph, &edges, &cfg.output_dir, &draw.name, &matches)?;
                for (i, path) in draw.paths.into_iter().enumerate() {
                    draw_component(
                        graph,
                        &edges,
                        &cfg.output_dir,
                        &format!("{}_{i}", draw.name),
                        &path.into_iter().collect(),
                    )?;
                }
            }
        }
    }
    Ok((to_rescore, gfa_paths))
}

pub fn pathracer_main(cfg: &PathracerConfig) -> io::Result<()> {
    let logsum = HmmerLogsumScope::new()?;
    let created = create_output_dir(&cfg.output_dir)?;
    let logger = Logger::new(Some(&cfg.output_dir.join("pathracer.log")), cfg.quiet)?;
    logsum.scoped(|| {
        logger.scoped(|| {
            if !created {
                path_log!("Output directory exists: {}", cfg.output_dir.display());
            }
            path_log!("Graph HMM aligning engine");
            if let Ok(limit) = stack_limit() {
                let limit = if limit == usize::MAX {
                    "UNLIMITED".into()
                } else {
                    limit.to_string()
                };
                path_log!("Soft stack limit: {limit}");
            }
            path_log!("Process ID: {}", std::process::id());

            let mut graph = Graph::new(0);
            let mut gfa = GfaReader::new(&cfg.load_from);
            let mut mapping = IdMapper::default();
            let k = gfa.to_graph(&mut graph, Some(&mut mapping))?;
            path_log!(
                "GFA segments: {}, links: {}",
                gfa.num_edges(),
                gfa.num_links()
            );
            if k == u32::MAX || (k != 0 && k % 2 == 0) || k != graph.k() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid k-mer length in GFA graph",
                ));
            }
            path_log!("Detected k: {k}");

            let mut scaffold_paths = Vec::with_capacity(gfa.num_paths() * 2);
            for path in gfa.paths() {
                let Some((&first, _)) = path.edges.split_first() else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "empty scaffold path in GFA",
                    ));
                };
                let mut contig = vec![first];
                for pair in path.edges.windows(2) {
                    if graph.edge_end(pair[0]) != graph.edge_start(pair[1]) {
                        let reverse = conjugate_path(&contig, graph.view().core());
                        scaffold_paths.push(std::mem::take(&mut contig));
                        scaffold_paths.push(reverse);
                    }
                    contig.push(pair[1]);
                }
                let reverse = conjugate_path(&contig, graph.view().core());
                scaffold_paths.push(contig);
                scaffold_paths.push(reverse);
            }
            let letters: usize = graph
                .canonical_edges()
                .map(|edge| {
                    (graph.edge_length(edge) + k as usize)
                        * if graph.conjugate_edge(edge) == edge {
                            1
                        } else {
                            2
                        }
                })
                .sum();
            path_log!(
                "Graph loaded. Total vertices: {}, edges: {}, letters: {letters}",
                graph.size(),
                graph.e_size()
            );
            path_log!(
                "Total graph paths {}, to score: {} paths",
                gfa.num_paths(),
                scaffold_paths.len()
            );

            let scaffold_paths = SuperpathIndex::new(scaffold_paths);
            let allowed_edges: HashSet<Vec<u8>> = cfg
                .edges
                .iter()
                .map(|id| {
                    id.iter()
                        .map(|&ch| if ch == b'^' { b'\'' } else { ch })
                        .collect()
                })
                .collect();
            let edges: Vec<_> = graph
                .edges()
                .filter(|edge| {
                    allowed_edges.is_empty()
                        || allowed_edges.contains(mapping[edge.int_id() as usize].as_bytes())
                })
                .collect();
            let (to_rescore, gfa_paths) = hmm_main(
                cfg,
                &graph,
                &edges,
                &scaffold_paths,
                &mapping,
                &logger,
                &logsum,
            )?;
            if cfg.rescore {
                path_log!("Total {} paths to rescore", to_rescore.len());
                let paths: Vec<_> = to_rescore.into_iter().collect();
                export_edges(
                    &paths,
                    graph.view(),
                    &scaffold_paths,
                    &cfg.output_dir.join("all.edges.fa"),
                    &mapping,
                )?;
            }
            if cfg.annotate_graph {
                let filename = cfg.output_dir.join("graph_with_hmm_paths.gfa");
                path_log!("Saving annotated graph to {}", filename.display());
                let mut output = BufWriter::new(File::create(filename)?);
                let mut writer = GfaPathWriter::with_naming(
                    &graph,
                    &mut output,
                    map_naming_f(&mapping, None),
                    Version::GfaV12,
                );
                const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");
                writer.write_segments_and_links("SPAdes", PACKAGE_VERSION.trim())?;
                for (name, path) in gfa_paths {
                    writer.write_paths(&path, &name, "")?;
                }
                output.flush()?;
            }
            path_log!("Pathracer successfully finished! Thanks for flying us!");
            Ok(())
        })
    })
}
