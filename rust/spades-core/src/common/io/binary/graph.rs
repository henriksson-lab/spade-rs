// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::assembly_graph::core::debruijn_data::{DeBruijnEdgeData, DeBruijnVertexData};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::core::graph_core::DataMaster;
use crate::common::sequence::sequence::Sequence;

use super::io_base::{IoSingle, IoSingleCodec, IoTraits};
use super::{BinIStream, BinOStream};

pub struct GraphCodec;
pub type GraphIo = IoSingle<GraphCodec>;

impl Default for GraphIo {
    fn default() -> Self {
        Self::new("debruijn graph", ".grseq", GraphCodec)
    }
}

impl IoTraits for Graph {
    type Io = GraphIo;
}

struct PendingLink {
    vertex: VertexId,
    first: EdgeId,
    second: EdgeId,
    first_conjugate: EdgeId,
    second_conjugate: EdgeId,
    overlap: u32,
}

impl IoSingleCodec<Graph> for GraphCodec {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        graph: &Graph,
    ) -> io::Result<()> {
        stream
            .write(&graph.vreserved())?
            .write(&graph.ereserved())?
            .write(&graph.link_size())?;
        stream.write(&graph.size())?;

        let mut saved_vertices = vec![false; graph.max_vid() as usize];
        for start in graph.vertices() {
            save_vertex(stream, graph, start, &mut saved_vertices)?;
            for edge in graph.outgoing_edges(start) {
                let conjugate = graph.conjugate_edge(edge);
                if conjugate < edge {
                    continue;
                }
                stream.write(&edge)?.write(&conjugate)?;
                save_vertex(stream, graph, graph.edge_end(edge), &mut saved_vertices)?;
                if !graph.edge_nucls(edge).bin_write(&mut stream.stream()) {
                    return Err(io::Error::other(
                        "could not write native graph edge sequence",
                    ));
                }
            }
            stream.write(&EdgeId::NONE)?;
        }
        Ok(())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        graph: &mut Graph,
    ) -> io::Result<()> {
        let reserved_vertices = stream.read::<usize>()?;
        let reserved_edges = stream.read::<usize>()?;
        let reserved_links = stream.read::<usize>()?;
        let vertex_count = stream.read::<usize>()?;
        if vertex_count > reserved_vertices || !vertex_count.is_multiple_of(2) {
            return Err(invalid_graph("invalid graph checkpoint vertex count"));
        }

        graph.clear();
        graph.reserve(reserved_vertices, reserved_edges);
        graph.lreserve(reserved_links);
        let result = load_topology(
            stream,
            graph,
            vertex_count,
            reserved_vertices,
            reserved_edges,
        );
        if result.is_err() {
            graph.clear();
        }
        result
    }
}

fn save_vertex<W: Write + ?Sized>(
    stream: &mut BinOStream<'_, W>,
    graph: &Graph,
    vertex: VertexId,
    saved_vertices: &mut [bool],
) -> io::Result<()> {
    let conjugate = graph.conjugate_vertex(vertex);
    stream.write(&vertex)?.write(&conjugate)?;
    if saved_vertices[vertex.int_id() as usize] {
        return Ok(());
    }
    let complex = graph.is_complex(vertex);
    stream.write(&complex)?;
    if complex {
        let links = graph.links(vertex);
        stream.write(&links.len())?;
        for &link_id in links {
            let link = graph.link(link_id);
            let (first, second) = link.link;
            stream
                .write(&first)?
                .write(&second)?
                .write(&graph.conjugate_edge(first))?
                .write(&graph.conjugate_edge(second))?
                .write(&link.overlap)?;
        }
    } else {
        stream.write(&(graph.vertex_length(vertex) as u32))?;
    }

    saved_vertices[vertex.int_id() as usize] = true;
    saved_vertices[conjugate.int_id() as usize] = true;
    Ok(())
}

fn load_topology<R: Read + ?Sized>(
    stream: &mut BinIStream<'_, R>,
    graph: &mut Graph,
    vertex_count: usize,
    reserved_vertices: usize,
    reserved_edges: usize,
) -> io::Result<()> {
    let mut pending = Vec::new();
    let mut listed = vec![false; reserved_vertices];
    for _ in 0..vertex_count {
        let start = stream.read::<VertexId>()?;
        let conjugate_start = stream.read::<VertexId>()?;
        let start_index = id_index(graph, start.int_id(), reserved_vertices)?;
        if std::mem::replace(&mut listed[start_index], true) {
            return Err(invalid_graph("duplicate graph checkpoint vertex record"));
        }
        try_add_vertex(
            stream,
            graph,
            start,
            conjugate_start,
            reserved_vertices,
            &mut pending,
        )?;

        loop {
            let edge = stream.read::<EdgeId>()?;
            if !edge.is_valid() {
                break;
            }
            let conjugate_edge = stream.read::<EdgeId>()?;
            let end = stream.read::<VertexId>()?;
            let conjugate_end = stream.read::<VertexId>()?;
            try_add_vertex(
                stream,
                graph,
                end,
                conjugate_end,
                reserved_vertices,
                &mut pending,
            )?;

            let mut sequence = Sequence::default();
            if !sequence.bin_read(&mut stream.stream()) {
                return Err(invalid_graph("could not read native graph edge sequence"));
            }
            let data = DeBruijnEdgeData::new(sequence);
            id_index(graph, edge.int_id(), reserved_edges)?;
            id_index(graph, conjugate_edge.int_id(), reserved_edges)?;
            if graph.contains_edge(edge) || graph.contains_edge(conjugate_edge) {
                return Err(invalid_graph("duplicate graph checkpoint edge ID"));
            }
            let is_self_conjugate =
                start == conjugate_end && graph.master().is_self_conjugate(&data);
            if is_self_conjugate != (edge == conjugate_edge) {
                return Err(invalid_graph(
                    "graph checkpoint edge conjugate disagrees with topology",
                ));
            }
            let added = graph.add_edge(start, end, data, edge, conjugate_edge);
            debug_assert_eq!(added, edge);
            debug_assert_eq!(graph.conjugate_edge(added), conjugate_edge);
        }
    }

    if graph.size() != vertex_count {
        return Err(invalid_graph(
            "graph checkpoint vertex count disagrees with topology",
        ));
    }

    // Vertex records can name links before their endpoint edges have been read.
    for link in &pending {
        if !graph.contains_edge(link.first)
            || !graph.contains_edge(link.second)
            || graph.conjugate_edge(link.first) != link.first_conjugate
            || graph.conjugate_edge(link.second) != link.second_conjugate
        {
            return Err(invalid_graph(
                "graph checkpoint link references an invalid edge pair",
            ));
        }
    }
    for link in pending {
        let id = graph.add_link(link.first, link.second, link.overlap);
        graph.add_vertex_link(link.vertex, id);
        graph.add_vertex_link(
            graph.conjugate_vertex(link.vertex),
            graph.conjugate_link(id),
        );
    }
    Ok(())
}

fn try_add_vertex<R: Read + ?Sized>(
    stream: &mut BinIStream<'_, R>,
    graph: &mut Graph,
    vertex: VertexId,
    conjugate: VertexId,
    reserved_vertices: usize,
    pending: &mut Vec<PendingLink>,
) -> io::Result<()> {
    id_index(graph, vertex.int_id(), reserved_vertices)?;
    id_index(graph, conjugate.int_id(), reserved_vertices)?;
    if graph.contains_vertex(vertex) {
        if graph.conjugate_vertex(vertex) != conjugate {
            return Err(invalid_graph("graph checkpoint vertex conjugates disagree"));
        }
        return Ok(());
    }
    if vertex == conjugate || graph.contains_vertex(conjugate) {
        return Err(invalid_graph("duplicate graph checkpoint vertex ID"));
    }

    let data = if stream.read::<bool>()? {
        let count = stream.read::<u32>()?;
        for _ in 0..count {
            pending.push(PendingLink {
                vertex,
                first: stream.read()?,
                second: stream.read()?,
                first_conjugate: stream.read()?,
                second_conjugate: stream.read()?,
                overlap: stream.read()?,
            });
        }
        DeBruijnVertexData::from_links(Vec::new())
    } else {
        DeBruijnVertexData::new(stream.read()?)
    };
    let added = graph.add_vertex(data, vertex, conjugate);
    debug_assert_eq!(added, vertex);
    debug_assert_eq!(graph.conjugate_vertex(added), conjugate);
    Ok(())
}

fn id_index(graph: &Graph, id: u64, reserved: usize) -> io::Result<usize> {
    let index = id
        .checked_sub(graph.min_id())
        .and_then(|index| usize::try_from(index).ok());
    index
        .filter(|&index| index < reserved)
        .ok_or_else(|| invalid_graph("graph checkpoint ID exceeds its reserved range"))
}

fn invalid_graph(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}
