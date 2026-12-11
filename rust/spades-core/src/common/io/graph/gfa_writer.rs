// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::io::utils::edge_namer::{CanonicalEdgeHelper, EdgeNamingF, id_naming_f};
use crate::common::sequence::sequence::Sequence;

use super::cigar::format_gfa_float;

pub trait GfaComponent {
    fn edges(&self) -> impl Iterator<Item = EdgeId> + '_;
    fn vertices(&self) -> impl Iterator<Item = VertexId> + '_;
    fn contains(&self, edge: EdgeId) -> bool;
}

pub struct GfaWriter<'g, 'n, 'w, W: ?Sized> {
    pub(crate) graph: &'g Graph,
    pub(crate) edge_namer: CanonicalEdgeHelper<'g, 'n>,
    pub(crate) stream: &'w mut W,
}

impl<'g, 'w, W: Write + ?Sized> GfaWriter<'g, 'static, 'w, W> {
    pub fn new(graph: &'g Graph, stream: &'w mut W) -> Self {
        Self::with_naming(graph, stream, id_naming_f(""))
    }
}

impl<'g, 'n, 'w, W: Write + ?Sized> GfaWriter<'g, 'n, 'w, W> {
    pub fn with_naming(graph: &'g Graph, stream: &'w mut W, naming: EdgeNamingF<'n>) -> Self {
        Self {
            graph,
            edge_namer: CanonicalEdgeHelper::new(graph, naming),
            stream,
        }
    }

    pub fn write_segments_and_links(&mut self, flavour: &str, package: &str) -> io::Result<()> {
        self.write_header(flavour, package)?;
        self.write_segments()?;
        self.write_links()
    }

    pub fn write_segments_and_links_component(
        &mut self,
        component: &impl GfaComponent,
        flavour: &str,
        package: &str,
    ) -> io::Result<()> {
        self.write_header(flavour, package)?;
        self.write_segments_component(component)?;
        self.write_links_component(component)
    }

    pub fn write_header(&mut self, flavour: &str, package: &str) -> io::Result<()> {
        writeln!(self.stream, "H\tsp:Z:{flavour}-{package}")
    }

    pub fn write_segments(&mut self) -> io::Result<()> {
        for edge in self.graph.canonical_edges() {
            write_segment(
                &self.edge_namer.edge_string(edge),
                self.graph.edge_nucls(edge),
                self.graph.coverage(edge),
                self.graph.kmer_multiplicity(edge),
                self.stream,
            )?;
        }
        Ok(())
    }

    pub fn write_links(&mut self) -> io::Result<()> {
        let graph = self.graph;
        for vertex in graph.canonical_vertices() {
            self.write_vertex_links(vertex)?;
        }
        Ok(())
    }

    pub(crate) fn write_segments_component(
        &mut self,
        component: &impl GfaComponent,
    ) -> io::Result<()> {
        for edge in component.edges() {
            if self.edge_namer.is_canonical(edge) {
                write_segment(
                    &self.edge_namer.edge_string(edge),
                    self.graph.edge_nucls(edge),
                    self.graph.coverage(edge),
                    self.graph.kmer_multiplicity(edge),
                    self.stream,
                )?;
            }
        }
        Ok(())
    }

    pub(crate) fn write_links_component(
        &mut self,
        component: &impl GfaComponent,
    ) -> io::Result<()> {
        for vertex in component.vertices() {
            if vertex <= self.graph.conjugate_vertex(vertex) {
                self.write_vertex_links_component(vertex, component)?;
            }
        }
        Ok(())
    }

    fn write_vertex_links(&mut self, vertex: VertexId) -> io::Result<()> {
        if self.graph.is_complex(vertex) {
            for &id in self.graph.links(vertex) {
                let link = self.graph.link(id);
                write_link(
                    link.link.0,
                    link.link.1,
                    link.overlap as usize,
                    self.stream,
                    &self.edge_namer,
                )?;
            }
        } else {
            for incoming in self.graph.incoming_edges(vertex) {
                for outgoing in self.graph.outgoing_edges(vertex) {
                    write_link(
                        incoming,
                        outgoing,
                        self.graph.vertex_length(vertex),
                        self.stream,
                        &self.edge_namer,
                    )?;
                }
            }
        }
        Ok(())
    }

    fn write_vertex_links_component(
        &mut self,
        vertex: VertexId,
        component: &impl GfaComponent,
    ) -> io::Result<()> {
        if self.graph.is_complex(vertex) {
            for &id in self.graph.links(vertex) {
                let link = self.graph.link(id);
                if component.contains(link.link.0) && component.contains(link.link.1) {
                    write_link(
                        link.link.0,
                        link.link.1,
                        link.overlap as usize,
                        self.stream,
                        &self.edge_namer,
                    )?;
                }
            }
        } else {
            for incoming in self.graph.incoming_edges(vertex) {
                if !component.contains(incoming) {
                    continue;
                }
                for outgoing in self.graph.outgoing_edges(vertex) {
                    if component.contains(outgoing) {
                        write_link(
                            incoming,
                            outgoing,
                            self.graph.vertex_length(vertex),
                            self.stream,
                            &self.edge_namer,
                        )?;
                    }
                }
            }
        }
        Ok(())
    }
}

fn write_segment<W: Write + ?Sized>(
    edge_id: &str,
    seq: &Sequence,
    coverage: f64,
    kmers: u64,
    stream: &mut W,
) -> io::Result<()> {
    writeln!(
        stream,
        "S\t{edge_id}\t{}\tDP:f:{}\tKC:i:{kmers}",
        seq.str(),
        format_gfa_float(coverage as f32)
    )
}

fn write_link<W: Write + ?Sized>(
    incoming: EdgeId,
    outgoing: EdgeId,
    overlap_size: usize,
    stream: &mut W,
    namer: &CanonicalEdgeHelper<'_, '_>,
) -> io::Result<()> {
    writeln!(
        stream,
        "L\t{}\t{}\t{overlap_size}M",
        namer.edge_orientation_string(incoming, "\t"),
        namer.edge_orientation_string(outgoing, "\t")
    )
}
