// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fmt::Write as _;
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::thread;

use crate::common::alignment::{
    sequence_mapper::{MappingPathFixer, ReadPathFinder, check_contiguous},
    sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::{
    components::graph_component::GraphComponent,
    core::graph::{EdgeId, Graph},
    paths::mapping_path::MappingPath,
};
use crate::common::io::{
    reads::{
        file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
        single_read::SingleRead,
    },
    utils::edge_namer::{CanonicalEdgeHelper, EdgeNamingF},
};
use crate::common::pipeline::sequence_mapper_gp_api::mapper_instance;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::toolchain::{
    edge_label_helper::EdgeLabelHelper,
    subgraph_utils::{ComponentExpander, write_component_with_dead_ends},
};
use crate::projects::spades_tools::{invalid_option, option_number, option_value};

use super::load_mapping_graph_pack;

pub const USAGE: &str = "Usage: cds-mapping-stats -k KMER -g GRAPH -q QUERIES [options]
Analyze the alignment of known CDS sequences on an assembly graph.
  -g, --graph PATH         GFA or native graph-pack prefix
  -q, --cds-queries PATH   FASTA with CDS sequences
  -p, --paths PATH         Write recovered graph paths
  -e, --edge-info PATH     Write edge usage information
  -c, --colors PATH        Write Bandage edge colors
  -s, --subgraph PREFIX    Write covered locality as GFA and list dead ends
  -t, --threads COUNT      Number of threads
  --workdir PATH           Scratch directory (default: ./tmp)";

pub struct GraphConfig {
    pub k: u32,
    pub graph_path: PathBuf,
    pub sequences: PathBuf,
    pub paths: Option<PathBuf>,
    pub edge_info: Option<PathBuf>,
    pub edge_color: Option<PathBuf>,
    pub subgraph_prefix: Option<PathBuf>,
    pub workdir: PathBuf,
    pub nthreads: usize,
}

pub fn process_cmdline(
    mut args: impl Iterator<Item = OsString>,
) -> io::Result<Option<GraphConfig>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let (mut k, mut graph_path, mut sequences) = (None, None, None);
    let (mut paths, mut edge_info, mut edge_color, mut subgraph_prefix) = (None, None, None, None);
    let mut workdir = PathBuf::from("./tmp");
    let mut nthreads = available / 2 + 1;
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = Some(option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE as u32)?),
            Some("-g" | "--graph") => graph_path = Some(option_value(&mut args, "--graph")?.into()),
            Some("-q" | "--cds-queries") => {
                sequences = Some(option_value(&mut args, "--cds-queries")?.into())
            }
            Some("-p" | "--paths") => paths = Some(option_value(&mut args, "--paths")?.into()),
            Some("-e" | "--edge-info") => {
                edge_info = Some(option_value(&mut args, "--edge-info")?.into())
            }
            Some("-c" | "--colors") => {
                edge_color = Some(option_value(&mut args, "--colors")?.into())
            }
            Some("-s" | "--subgraph") => {
                subgraph_prefix = Some(option_value(&mut args, "--subgraph")?.into())
            }
            Some("-t" | "--threads") => {
                nthreads = option_number(&mut args, "--threads", 1_usize..)?.min(available)
            }
            Some("--workdir") => workdir = option_value(&mut args, "--workdir")?.into(),
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    Ok(Some(GraphConfig {
        k: k.ok_or_else(|| invalid_option("-k is required"))?,
        graph_path: graph_path.ok_or_else(|| invalid_option("--graph is required"))?,
        sequences: sequences.ok_or_else(|| invalid_option("--cds-queries is required"))?,
        paths,
        edge_info,
        edge_color,
        subgraph_prefix,
        workdir,
        nthreads,
    }))
}

fn mapping_path_stats(
    graph: &Graph,
    name: &str,
    query_kmer_length: usize,
    path: &MappingPath<EdgeId>,
    naming: &EdgeNamingF<'_>,
) {
    let mut report = String::from("MappingPath ( ");
    for (i, (edge, range)) in path.iter().enumerate() {
        if i != 0 {
            report.push_str(" ; ");
        }
        write!(&mut report, "{}: {range}", naming(graph, edge)).expect("write string");
    }
    eprintln!("{report} )");

    let mut position = 0;
    for (_, range) in path {
        let query = range.initial_range;
        if query.start_pos > position {
            eprintln!(
                "GAP while mapping {name} of length {} between {position} and {}",
                query.start_pos - position,
                query.start_pos
            );
        }
        position = query.end_pos;
    }
    if query_kmer_length > position {
        eprintln!(
            "GAP while mapping {name} of length {} between {position} and {query_kmer_length}",
            query_kmer_length - position
        );
    }
}

type Usage = BTreeMap<EdgeId, Vec<Vec<u8>>>;

fn used_on_both_sides(graph: &Graph, edge: EdgeId, usage: &Usage) -> bool {
    let used = |edge| usage.contains_key(&edge) || usage.contains_key(&graph.conjugate_edge(edge));
    graph.outgoing_edges(graph.edge_end(edge)).any(used)
        && graph.incoming_edges(graph.edge_start(edge)).any(used)
}

fn save_edge_usage(
    graph: &Graph,
    labels: &EdgeLabelHelper,
    usage: &Usage,
    mut info: Option<BufWriter<File>>,
    mut colors: Option<BufWriter<File>>,
) -> io::Result<()> {
    if let Some(output) = &mut colors {
        writeln!(output, "Name,color")?;
    }
    let mut suspicious = Vec::new();
    let mut suspicious_length = 0;
    for edge in graph.canonical_edges() {
        let label = labels.label(edge);
        let names = usage.get(&edge);
        if let Some(output) = &mut info {
            output.write_all(label.as_bytes())?;
            if let Some(names) = names {
                for name in names {
                    output.write_all(b"\t")?;
                    output.write_all(name)?;
                }
            }
            output.write_all(b"\n")?;
        }
        if names.is_some() {
            if let Some(output) = &mut colors {
                writeln!(output, "{label},green")?;
            }
        } else if used_on_both_sides(graph, edge, usage) {
            if let Some(output) = &mut colors {
                writeln!(output, "{label},red")?;
            }
            suspicious.push(label);
            suspicious_length += graph.edge_length(edge);
        }
    }
    eprintln!(
        "Suspicious edge cnt: {}; total ({}-mer) length: {suspicious_length}",
        suspicious.len(),
        graph.k() + 1
    );
    eprintln!("Suspicious edges: {}", suspicious.join(","));
    if let Some(mut output) = info {
        output.flush()?;
    }
    if let Some(mut output) = colors {
        output.flush()?;
    }
    Ok(())
}

pub fn run(config: GraphConfig) -> io::Result<()> {
    create_dir_all(&config.workdir)?;
    let (pack, labels) = load_mapping_graph_pack(
        config.k,
        &config.graph_path,
        &config.workdir,
        0,
        config.nthreads,
    )?;
    let graph = &pack.graph;
    let canonical = CanonicalEdgeHelper::new(graph, labels.edge_naming_f());
    let naming = labels.edge_naming_f();
    let mapper = mapper_instance(&pack);
    let path_finder = ReadPathFinder::new(graph, false, MappingPathFixer::LENGTH_BOUND_DEFAULT);
    let mut output = config
        .paths
        .as_ref()
        .map(File::create)
        .transpose()?
        .map(BufWriter::new);
    let mut reader = FileReadStream::new(&config.sequences, FileReadFlags::default())?;
    let mut read = SingleRead::default();
    let mut usage = Usage::new();
    while !reader.eof() {
        reader.read(&mut read)?;
        let name = String::from_utf8_lossy(read.name());
        if !read.is_valid() {
            eprintln!("Non-ACGT symbols in {name}. Skipping mapping statistics");
            continue;
        }
        if let Some(output) = &mut output {
            output.write_all(read.name())?;
            output.write_all(b"\n")?;
        }
        let mapping = mapper.map_read(&read, false);
        if mapping.empty() {
            eprintln!("Failed to align {name}");
            continue;
        }
        mapping_path_stats(
            graph,
            &name,
            read.size() - config.k as usize,
            &mapping,
            &naming,
        );
        let fixed_path = path_finder.find_read_path(&mapping);
        if !check_contiguous(graph, &fixed_path) {
            eprintln!("Could not recover a continuous path for {name}");
        }
        for (i, edge) in fixed_path.into_iter().enumerate() {
            usage
                .entry(canonical.canonical(edge))
                .or_default()
                .push(read.name().to_vec());
            if let Some(output) = &mut output {
                if i != 0 {
                    output.write_all(b",")?;
                }
                output.write_all(canonical.edge_orientation_string(edge, "").as_bytes())?;
            }
        }
        if let Some(output) = &mut output {
            output.write_all(b"\n")?;
        }
    }
    reader.close()?;
    if let Some(mut output) = output {
        output.flush()?;
    }
    if config.edge_info.is_some() || config.edge_color.is_some() {
        let info = config
            .edge_info
            .map(File::create)
            .transpose()?
            .map(BufWriter::new);
        let colors = config
            .edge_color
            .map(File::create)
            .transpose()?
            .map(BufWriter::new);
        save_edge_usage(graph, &labels, &usage, info, colors)?;
    }
    if let Some(prefix) = config.subgraph_prefix {
        let component = GraphComponent::from_edges(graph, usage.keys(), true, "");
        let component = ComponentExpander::new(graph).expand(&component);
        write_component_with_dead_ends(&component, &prefix, &*naming)?;
    }
    Ok(())
}
