// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeSet,
    io::{self, Write},
};

use crate::common::assembly_graph::{
    components::graph_component::ComponentGraph,
    core::graph::{EdgeId, Graph, VertexId},
};

use super::{
    graph_colorer::GraphColorer,
    graph_labeler::GraphLabeler,
    graph_print_utils::{
        BaseEdge, BaseVertex, DotPairedGraphRecorder, DotSingleGraphRecorder, GraphRecorder,
        PairedVertex,
    },
    vertex_linker::VertexLinker,
};

pub trait GraphPrinter {
    fn open(&mut self) -> io::Result<()>;
    fn close(&mut self) -> io::Result<()>;
    fn add_vertex(&mut self, vertex: VertexId) -> io::Result<()>;
    fn add_edge(&mut self, edge: EdgeId) -> io::Result<()>;

    fn manage_drawn(&self, vertex: VertexId, drawn: &mut BTreeSet<VertexId>) {
        drawn.insert(vertex);
    }

    fn add_vertices(&mut self, vertices: impl IntoIterator<Item = VertexId>) -> io::Result<()>
    where
        Self: Sized,
    {
        let mut drawn = BTreeSet::new();
        for vertex in vertices {
            if !drawn.contains(&vertex) {
                self.add_vertex(vertex)?;
                self.manage_drawn(vertex, &mut drawn);
            }
        }
        Ok(())
    }

    fn add_edges(&mut self, edges: impl IntoIterator<Item = EdgeId>) -> io::Result<()>
    where
        Self: Sized,
    {
        for edge in edges {
            self.add_edge(edge)?;
        }
        Ok(())
    }
}

struct GraphPrinterData<'a, G> {
    graph: &'a G,
    labeler: &'a dyn GraphLabeler,
    colorer: &'a dyn GraphColorer,
    linker: &'a dyn VertexLinker,
}

impl<G> GraphPrinterData<'_, G> {
    fn create_base_vertex<Id>(&self, id: Id, vertex: VertexId) -> BaseVertex<Id> {
        BaseVertex::new(
            id,
            self.labeler.vertex_label(vertex),
            self.linker.get_value(vertex),
            self.colorer.vertex_color(vertex),
        )
    }

    fn create_base_edge<Id>(&self, from: Id, to: Id, edge: EdgeId) -> BaseEdge<Id> {
        BaseEdge::new(
            from,
            to,
            self.labeler.edge_label(edge),
            self.colorer.edge_color(edge),
        )
    }
}

pub struct SingleGraphPrinter<'a, G = Graph> {
    data: GraphPrinterData<'a, G>,
    recorder: DotSingleGraphRecorder<'a, u64>,
}

impl<'a, G: ComponentGraph> SingleGraphPrinter<'a, G> {
    pub fn new(
        graph: &'a G,
        output: &'a mut dyn Write,
        labeler: &'a dyn GraphLabeler,
        colorer: &'a dyn GraphColorer,
        linker: &'a dyn VertexLinker,
    ) -> Self {
        Self {
            data: GraphPrinterData {
                graph,
                labeler,
                colorer,
                linker,
            },
            recorder: DotSingleGraphRecorder::new(output),
        }
    }
}

impl<G: ComponentGraph> GraphPrinter for SingleGraphPrinter<'_, G> {
    fn open(&mut self) -> io::Result<()> {
        self.recorder.start_graph_record("graph_picture")
    }

    fn close(&mut self) -> io::Result<()> {
        self.recorder.end_graph_record()
    }

    fn add_vertex(&mut self, vertex: VertexId) -> io::Result<()> {
        self.recorder
            .record_vertex(self.data.create_base_vertex(vertex.int_id(), vertex))
    }

    fn add_edge(&mut self, edge: EdgeId) -> io::Result<()> {
        let graph = self.data.graph;
        self.recorder.record_edge(self.data.create_base_edge(
            graph.edge_start(edge).int_id(),
            graph.edge_end(edge).int_id(),
            edge,
        ))
    }
}

pub struct PairedGraphPrinter<'a, G = Graph> {
    data: GraphPrinterData<'a, G>,
    recorder: DotPairedGraphRecorder<'a, u64>,
}

impl<'a, G: ComponentGraph> PairedGraphPrinter<'a, G> {
    pub fn new(
        graph: &'a G,
        output: &'a mut dyn Write,
        labeler: &'a dyn GraphLabeler,
        colorer: &'a dyn GraphColorer,
        linker: &'a dyn VertexLinker,
    ) -> Self {
        Self {
            data: GraphPrinterData {
                graph,
                labeler,
                colorer,
                linker,
            },
            recorder: DotPairedGraphRecorder::new(output),
        }
    }

    fn create_double_vertex(&self, vertex: VertexId) -> PairedVertex<u64> {
        let conjugate = self.data.graph.conjugate_vertex(vertex);
        (
            self.data.create_base_vertex(vertex.int_id(), vertex),
            self.data.create_base_vertex(conjugate.int_id(), conjugate),
        )
    }

    fn create_double_vertex_id(&self, vertex: VertexId) -> (u64, u64) {
        (
            vertex.int_id(),
            self.data.graph.conjugate_vertex(vertex).int_id(),
        )
    }
}

impl<G: ComponentGraph> GraphPrinter for PairedGraphPrinter<'_, G> {
    fn open(&mut self) -> io::Result<()> {
        self.recorder.start_graph_record("graph_picture")
    }

    fn close(&mut self) -> io::Result<()> {
        self.recorder.end_graph_record()
    }

    fn add_vertex(&mut self, vertex: VertexId) -> io::Result<()> {
        let pair = self.create_double_vertex(vertex);
        self.recorder.record_vertex(pair)
    }

    fn add_edge(&mut self, edge: EdgeId) -> io::Result<()> {
        let graph = self.data.graph;
        let from = self.create_double_vertex_id(graph.edge_start(edge));
        let to = self.create_double_vertex_id(graph.edge_end(edge));
        self.recorder
            .record_edge(self.data.create_base_edge(from, to, edge))
    }

    fn manage_drawn(&self, vertex: VertexId, drawn: &mut BTreeSet<VertexId>) {
        drawn.insert(vertex);
        drawn.insert(self.data.graph.conjugate_vertex(vertex));
    }
}
