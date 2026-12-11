// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::create_dir_all;
use std::io;
use std::path::{Path, PathBuf};
use std::thread;

use crate::common::assembly_graph::{
    components::graph_component::GraphComponent,
    dijkstra::neighbours_iterator::UnorientedNeighbourIteratorFactory,
    graph_support::genomic_quality::EdgeQuality,
};
use crate::common::io::{
    append_suffix,
    reads::{
        file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
        single_read::SingleRead,
    },
};
use crate::common::pipeline::{
    graph_pack::{GraphPack, GraphPackOptions},
    graph_pack_helpers::{ensure_basic_mapping, ensure_debug_info},
};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::toolchain::{
    edge_label_helper::EdgeLabelHelper,
    subgraph_utils::{ComponentExpander, write_component_with_dead_ends},
    utils::load_graph_pack,
};
use crate::common::visualization::position_filler::fill_pos_from_file;
use crate::projects::spades_tools::{invalid_option, option_number, option_value};

use super::bin_refinement::{Dfs, EdgeSet, annotate_edges, annotate_extra_edges, draw_component};

pub const USAGE: &str = "Usage: mag-improve <graph.gfa|graph-pack-prefix> <bin-contigs.fasta> <output-prefix> [-k KMER] [-r REFERENCE] [-t THREADS] [--tmpdir DIR]";

pub struct GraphConfig {
    pub k: u32,
    pub graph: PathBuf,
    pub core_contigs: PathBuf,
    pub reference: Option<PathBuf>,
    pub tmpdir: PathBuf,
    pub out_prefix: PathBuf,
    pub nthreads: usize,
}

pub fn process_cmdline(
    mut args: impl Iterator<Item = OsString>,
) -> io::Result<Option<GraphConfig>> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let mut k = 55;
    let mut reference = None;
    let mut tmpdir = PathBuf::from("tmp");
    let mut nthreads = available / 2 + 1;
    let mut positional = Vec::new();
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE as u32)?,
            Some("-r" | "--reference") => {
                reference = Some(option_value(&mut args, "--reference")?.into())
            }
            Some("-t" | "--threads") => {
                nthreads = option_number(&mut args, "--threads", 1_usize..)?.min(available)
            }
            Some("--tmpdir") => tmpdir = option_value(&mut args, "--tmpdir")?.into(),
            Some("-h" | "--help") => return Ok(None),
            Some("--") => {
                positional.extend(args.map(PathBuf::from));
                break;
            }
            Some(option) if option.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ => positional.push(option.into()),
        }
    }
    let [graph, core_contigs, out_prefix] = positional
        .try_into()
        .map_err(|_| invalid_option("expected a graph, bin contigs, and output prefix"))?;
    Ok(Some(GraphConfig {
        k,
        graph,
        core_contigs,
        reference,
        tmpdir,
        out_prefix,
        nthreads,
    }))
}

fn draw_neighbour_components(
    pack: &mut GraphPack,
    bin_contigs: &Path,
    annotation: &EdgeQuality,
    pictures: &Path,
    edge_length_bound: usize,
) -> io::Result<()> {
    pack.set_attached(pack.edge_positions_handler(), true);
    fill_pos_from_file(pack, bin_contigs, b"bin_", true)?;
    let graph = &pack.graph;
    let annotated = annotation.positive_qual_edges();
    let mut considered = EdgeSet::new();
    for &edge in &annotated {
        if graph.edge_length(edge) >= edge_length_bound && !considered.contains(&edge) {
            let mut dfs = Dfs::<UnorientedNeighbourIteratorFactory>::new(
                graph,
                edge,
                edge_length_bound,
                50,
                None,
            );
            let in_limit = dfs.run();
            considered.extend(dfs.border_sources());
            if in_limit {
                let filename = pictures.join(format!("{}.dot", edge.int_id()));
                draw_component(
                    graph,
                    dfs.reached(),
                    &filename,
                    &annotated,
                    &EdgeSet::new(),
                    Some(&pack.edge_positions),
                )?;
            }
        }
    }
    pack.edge_positions.clear();
    pack.set_attached(pack.edge_positions_handler(), false);
    Ok(())
}

fn read_reference(path: &Path) -> io::Result<Vec<Vec<u8>>> {
    let mut reader = FileReadStream::new(path, FileReadFlags::default())?;
    let mut read = SingleRead::default();
    let mut result = Vec::new();
    while !reader.eof() {
        reader.read(&mut read)?;
        result.push(read.get_sequence_string().to_vec());
    }
    reader.close()?;
    Ok(result)
}

pub fn run(config: GraphConfig) -> io::Result<()> {
    create_dir_all(&config.tmpdir)?;
    let reference = config
        .reference
        .as_deref()
        .map(read_reference)
        .transpose()?
        .unwrap_or_default();
    let mut pack = GraphPack::new(
        config.k,
        &config.tmpdir,
        &reference,
        GraphPackOptions {
            library_count: 1,
            flanking_range: 50,
            max_mapping_gap: 0,
            max_gap_diff: 0,
            nthreads: config.nthreads,
        },
        true,
    );
    let labels = EdgeLabelHelper::new(load_graph_pack(&mut pack, &config.graph)?);
    pack.set_attached(pack.kmer_mapper_handler(), true);
    ensure_basic_mapping(&mut pack, true)?;
    let annotation = EdgeQuality::new(config.k);
    annotation.attach(&mut pack.graph);
    let coverage = annotate_edges(&pack, &annotation, &config.core_contigs)?;
    if !reference.is_empty() {
        ensure_debug_info(&mut pack)?;
    }

    let pictures = append_suffix(&config.out_prefix, "_neighbourhoods");
    create_dir_all(&pictures)?;
    draw_neighbour_components(
        &mut pack,
        &config.core_contigs,
        &annotation,
        &pictures,
        2500,
    )?;
    annotate_extra_edges(&pack, &annotation, coverage, &config.out_prefix)?;

    let graph = &pack.graph;
    let component = GraphComponent::from_edges(graph, annotation.positive_qual_edges(), false, "");
    let component = ComponentExpander::new(graph).expand(&component);
    write_component_with_dead_ends(&component, &config.out_prefix, &*labels.edge_naming_f())
}
