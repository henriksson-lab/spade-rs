// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::thread;

use crate::common::adt::concurrent_dsu::ConcurrentDsu;
use crate::common::assembly_graph::components::graph_component::GraphComponent;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, GraphView, VertexId};
use crate::common::assembly_graph::core::graph_iterators::IterationHelper;
use crate::common::assembly_graph::paths::bidirectional_path_io::bidirectional_path_output::{
    GfaPathWriter, Version,
};
use crate::common::io::graph::gfa_reader::{GfaPath, GfaReader};
use crate::common::io::utils::edge_namer::map_naming_f;
use crate::common::io::utils::id_mapper::IdMapper;

use super::invalid_option;

pub const USAGE: &str = "Usage: spades-gfa-split <graph.gfa> <output-directory>";
const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

pub struct Args {
    pub graph: PathBuf,
    pub output_base: PathBuf,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    match (args.next(), args.next(), args.next()) {
        (Some(help), None, None) if help == "-h" || help == "--help" => Ok(None),
        (Some(graph), Some(output_base), None) => Ok(Some(Args {
            graph: graph.into(),
            output_base: output_base.into(),
        })),
        _ => Err(invalid_option("expected a GFA graph and output directory")),
    }
}

struct WeaklyConnectedComponentsFinder<'a> {
    graph: GraphView<'a>,
}

impl WeaklyConnectedComponentsFinder<'_> {
    fn run(&self, components: &ConcurrentDsu, max_id: usize) -> usize {
        let graph = self.graph.core();
        let nthreads = thread::available_parallelism().map_or(1, usize::from);
        let edges = IterationHelper::<_, EdgeId>::new(graph);
        thread::scope(|scope| {
            for range in edges.ranges(nthreads) {
                scope.spawn(move || {
                    for edge in range {
                        let start = graph.edge_start(edge);
                        let end = graph.edge_end(edge);
                        components.unite(start.int_id() as usize, end.int_id() as usize);
                        components.unite(
                            graph.conjugate_vertex(start).int_id() as usize,
                            end.int_id() as usize,
                        );
                        components.unite(
                            graph.conjugate_vertex(end).int_id() as usize,
                            start.int_id() as usize,
                        );
                    }
                });
            }
        });
        components.num_sets() - (max_id + 1 - graph.size())
    }
}

#[derive(Default)]
struct Component<'a> {
    vertices: Vec<VertexId>,
    paths: Vec<&'a GfaPath>,
}

pub fn run(args: Args) -> io::Result<()> {
    let mut id_mapper = IdMapper::default();
    let mut graph = Graph::new(0);
    let mut gfa = GfaReader::new(args.graph);
    let k = gfa.to_graph(&mut graph, Some(&mut id_mapper))?;
    eprintln!(
        "GFA segments: {}, links: {}, paths: {}",
        gfa.num_edges(),
        gfa.num_links(),
        gfa.num_paths()
    );
    if k == u32::MAX {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Failed to determine k-mer length",
        ));
    }
    if k != 0 && k % 2 == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "k-mer length must be odd",
        ));
    }

    let max_id = graph.max_vid() as usize;
    let components = ConcurrentDsu::new(max_id + 1);
    let component_count = WeaklyConnectedComponentsFinder {
        graph: graph.view(),
    }
    .run(&components, max_id);
    let mut roots = BTreeMap::new();
    let mut subgraphs = Vec::with_capacity(component_count);
    for vertex in graph.vertices() {
        let root = components.find_set(vertex.int_id() as usize);
        let index = *roots.entry(root).or_insert_with(|| {
            let index = subgraphs.len();
            subgraphs.push(Component {
                vertices: Vec::with_capacity(components.set_size(root)),
                ..Component::default()
            });
            index
        });
        subgraphs[index].vertices.push(vertex);
    }
    for path in gfa.paths() {
        let first = path.edges.first().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GFA path {} contains no edges", path.name),
            )
        })?;
        let root = components.find_set(graph.edge_end(*first).int_id() as usize);
        subgraphs[roots[&root]].paths.push(path);
    }

    create_dir_all(&args.output_base)?;
    for (index, subgraph) in subgraphs.iter().enumerate() {
        let component = GraphComponent::from_vertices(&graph, &subgraph.vertices, true, "");
        let path = args.output_base.join(format!("subgraph_{index}.gfa"));
        let mut output = BufWriter::new(File::create(path)?);
        let mut writer = GfaPathWriter::with_naming(
            &graph,
            &mut output,
            map_naming_f(&id_mapper, None),
            Version::GfaV12,
        );
        writer.write_segments_and_links_component(&component, "SPAdes", PACKAGE_VERSION.trim())?;
        for path in &subgraph.paths {
            writer.write_gfa_path(path, "")?;
        }
        output.flush()?;
    }
    eprintln!(
        "Written {} components, total vertices: {}",
        subgraphs.len(),
        graph.size()
    );
    Ok(())
}
