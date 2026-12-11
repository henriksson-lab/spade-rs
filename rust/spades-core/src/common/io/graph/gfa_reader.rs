// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::path::PathBuf;

use crate::common::assembly_graph::core::debruijn_data::{DeBruijnEdgeData, DeBruijnVertexData};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::io::open_gzip_transparent;
use crate::common::io::utils::id_mapper::IdMapper;
use crate::common::sequence::sequence::Sequence;

use super::gfa::{CigarString, GapLink, Link, Path, Record, Segment, get_tag_value, parse_record};

#[derive(Clone, Debug, Default)]
pub struct GfaPath {
    pub name: String,
    pub edges: Vec<EdgeId>,
}

impl GfaPath {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            edges: Vec::new(),
        }
    }
}

pub type GapLinks = Vec<(EdgeId, EdgeId)>;
type Links = Vec<(EdgeId, EdgeId, CigarString)>;

pub struct GfaReader {
    filename: PathBuf,
    paths: Vec<GfaPath>,
    gap_links: GapLinks,
    num_edges: usize,
    num_links: usize,
}

impl GfaReader {
    pub fn new(filename: impl Into<PathBuf>) -> Self {
        Self {
            filename: filename.into(),
            paths: Vec::new(),
            gap_links: Vec::new(),
            num_edges: 0,
            num_links: 0,
        }
    }

    pub fn num_edges(&self) -> usize {
        self.num_edges
    }

    pub fn num_links(&self) -> usize {
        self.num_links
    }

    pub fn num_paths(&self) -> usize {
        self.paths.len()
    }

    pub fn num_gaplinks(&self) -> usize {
        self.gap_links.len()
    }

    pub fn paths(&self) -> &[GfaPath] {
        &self.paths
    }

    pub fn paths_mut(&mut self) -> &mut [GfaPath] {
        &mut self.paths
    }

    pub fn jumps(&self) -> &[(EdgeId, EdgeId)] {
        &self.gap_links
    }

    pub fn jumps_mut(&mut self) -> &mut [(EdgeId, EdgeId)] {
        &mut self.gap_links
    }

    pub fn to_graph(
        &mut self,
        graph: &mut Graph,
        id_mapper: Option<&mut IdMapper<String>>,
    ) -> io::Result<u32> {
        let mut input = open_gzip_transparent(&self.filename, 16_384)?;
        self.num_links = 0;
        self.num_edges = 0;
        self.paths.clear();
        self.gap_links.clear();

        let mut local_mapper = IdMapper::default();
        let mapper = id_mapper.unwrap_or(&mut local_mapper);
        let mut links = Links::new();
        let mut bytes = Vec::new();
        while input.read_until(b'\n', &mut bytes)? != 0 {
            let line = bytes.strip_suffix(b"\n").unwrap_or(&bytes);
            if let Some(record) = std::str::from_utf8(line).ok().and_then(parse_record) {
                match record {
                    Record::Segment(segment) => {
                        self.num_edges += 1;
                        handle_segment(&segment, mapper, graph);
                    }
                    Record::Link(link) => {
                        self.num_links += 1;
                        handle_link(&mut links, link, mapper, graph)?;
                    }
                    Record::Path(path) => handle_path(&mut self.paths, &path, mapper, graph)?,
                    Record::GapLink(link) => {
                        handle_gap_link(&mut self.gap_links, &link, mapper, graph)?
                    }
                    Record::Header(_) | Record::Walk(_) => {}
                }
            }
            bytes.clear();
        }

        let (k, simple) = process_links(graph, &links);
        let dangling_ends: Vec<_> = graph
            .edges()
            .filter(|&edge| !graph.edge_end(edge).is_valid())
            .collect();
        for edge in dangling_ends {
            let vertex_data = if simple {
                DeBruijnVertexData::new(k)
            } else {
                DeBruijnVertexData::from_links(Vec::new())
            };
            let mut helper = graph.get_construction_helper();
            let vertex = helper.create_vertex(vertex_data, VertexId::NONE, VertexId::NONE);
            helper.link_incoming_edge(vertex, edge);
        }

        let isolated_vertices: Vec<_> = graph
            .vertices()
            .filter(|&vertex| {
                graph.outgoing_edge_count(vertex) == 0 && graph.incoming_edge_count(vertex) == 0
            })
            .collect();
        for vertex in isolated_vertices {
            if graph.contains_vertex(vertex) {
                graph.delete_vertex(vertex);
            }
        }

        if k != u32::MAX {
            graph.get_construction_helper().master_mut().set_k(k);
        }
        Ok(k)
    }
}

fn handle_segment(record: &Segment<'_>, mapper: &mut IdMapper<String>, graph: &mut Graph) {
    let coverage = get_tag_value::<i64>(b"KC", &record.tags).unwrap_or_default() as u32;
    let sequence = Sequence::from_sequence(record.seq.as_bytes(), false);
    let edge = graph.get_construction_helper().add_edge(
        DeBruijnEdgeData::new(sequence),
        EdgeId::NONE,
        EdgeId::NONE,
    );

    let conjugate = graph.conjugate_edge(edge);
    graph.set_raw_coverage(edge, coverage);
    graph.set_raw_coverage(conjugate, coverage);
    mapper.map(record.name.to_owned(), edge.int_id() as usize);
    if edge != conjugate {
        mapper.map(format!("{}'", record.name), conjugate.int_id() as usize);
    }
}

fn handle_link(
    links: &mut Links,
    record: Link<'_>,
    mapper: &IdMapper<String>,
    graph: &Graph,
) -> io::Result<()> {
    let first = oriented_edge(record.lhs, record.lhs_revcomp, mapper, graph)?;
    let second = oriented_edge(record.rhs, record.rhs_revcomp, mapper, graph)?;
    links.push((first, second, record.overlap));
    Ok(())
}

fn handle_gap_link(
    links: &mut GapLinks,
    record: &GapLink<'_>,
    mapper: &IdMapper<String>,
    graph: &Graph,
) -> io::Result<()> {
    let first = oriented_edge(record.lhs, record.lhs_revcomp, mapper, graph)?;
    let second = oriented_edge(record.rhs, record.rhs_revcomp, mapper, graph)?;
    links.push((first, second));
    Ok(())
}

fn handle_path(
    paths: &mut Vec<GfaPath>,
    record: &Path<'_>,
    mapper: &IdMapper<String>,
    graph: &Graph,
) -> io::Result<()> {
    let mut path = GfaPath::new(record.name);
    for &segment in &record.segments {
        let (name, orientation) = segment.split_at(segment.len() - 1);
        path.edges
            .push(oriented_edge(name, orientation == "-", mapper, graph)?);
    }
    paths.push(path);
    Ok(())
}

fn oriented_edge(
    name: &str,
    rc: bool,
    mapper: &IdMapper<String>,
    graph: &Graph,
) -> io::Result<EdgeId> {
    let id = mapper.find_index(name).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("GFA record references unknown segment {name}"),
        )
    })?;
    let edge = EdgeId::new(id as u64);
    Ok(if rc { graph.conjugate_edge(edge) } else { edge })
}

fn process_links(graph: &mut Graph, links: &Links) -> (u32, bool) {
    let mut k = u32::MAX;
    let mut simple = true;
    for (_, _, overlap) in links {
        let [operation] = overlap.as_slice() else {
            k = 0;
            simple = false;
            break;
        };
        if operation.op != b'M' {
            k = 0;
            simple = false;
            break;
        }
        if k == u32::MAX {
            k = operation.count;
        } else if k != 0 && k != operation.count {
            k = 0;
            simple = false;
            break;
        }
    }

    for (first, second, overlap) in links {
        let first = *first;
        let second = *second;
        let overlap = overlap
            .iter()
            .fold(0u32, |count, operation| count.wrapping_add(operation.count));

        if !graph.edge_end(first).is_valid() {
            let mut helper = graph.get_construction_helper();
            let vertex = helper.create_vertex(
                DeBruijnVertexData::from_links(Vec::new()),
                VertexId::NONE,
                VertexId::NONE,
            );
            helper.link_incoming_edge(vertex, first);
        }
        if !graph.edge_end(graph.conjugate_edge(second)).is_valid() {
            let mut helper = graph.get_construction_helper();
            let vertex = helper.create_vertex(
                DeBruijnVertexData::from_links(Vec::new()),
                VertexId::NONE,
                VertexId::NONE,
            );
            helper.link_outgoing_edge(vertex, second);
        }

        let v1 = graph.edge_end(first);
        let v2 = graph.edge_start(second);
        let conjugate1 = graph.conjugate_vertex(v1);
        let conjugate2 = graph.conjugate_vertex(v2);
        if simple {
            for vertex in [v1, v2, conjugate1, conjugate2] {
                graph.set_overlap(vertex, overlap);
            }
        } else {
            let id = graph.add_link(first, second, overlap);
            graph.add_vertex_link(v1, id);
            graph.add_vertex_link(conjugate1, graph.conjugate_link(id));
            if v1 != v2 {
                let links = graph.move_links(v2);
                graph.add_links(v1, &links);
                let conjugate_links = graph.move_links(conjugate2);
                graph.add_links(conjugate1, &conjugate_links);
            }
        }
        graph.get_construction_helper().link_edges(first, second);
    }

    (k, simple)
}
