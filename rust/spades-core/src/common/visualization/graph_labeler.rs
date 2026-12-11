// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    handlers::edges_position_handler::EdgesPositionHandler,
};

pub trait GraphLabeler {
    fn vertex_label(&self, _: VertexId) -> String {
        String::new()
    }

    fn edge_label(&self, _: EdgeId) -> String {
        String::new()
    }
}

pub struct AbstractGraphLabeler<'g> {
    graph: &'g Graph,
}

impl<'g> AbstractGraphLabeler<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self { graph }
    }

    pub fn graph(&self) -> &'g Graph {
        self.graph
    }
}

impl GraphLabeler for AbstractGraphLabeler<'_> {}

#[derive(Default)]
pub struct EmptyGraphLabeler;

impl GraphLabeler for EmptyGraphLabeler {}

pub struct StrGraphLabeler<'g>(&'g Graph);

impl<'g> StrGraphLabeler<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self(graph)
    }
}

impl GraphLabeler for StrGraphLabeler<'_> {
    fn vertex_label(&self, vertex: VertexId) -> String {
        self.0.vertex_str(vertex)
    }

    fn edge_label(&self, edge: EdgeId) -> String {
        self.0.edge_str(edge)
    }
}

pub struct LengthIdGraphLabeler<'g>(&'g Graph);

impl<'g> LengthIdGraphLabeler<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self(graph)
    }
}

impl GraphLabeler for LengthIdGraphLabeler<'_> {
    fn vertex_label(&self, vertex: VertexId) -> String {
        self.0.vertex_str(vertex)
    }

    fn edge_label(&self, edge: EdgeId) -> String {
        format!("{} (id: {})", self.0.edge_length(edge), edge.int_id())
    }
}

pub struct LengthGraphLabeler<'g>(&'g Graph);

impl<'g> LengthGraphLabeler<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self(graph)
    }
}

impl GraphLabeler for LengthGraphLabeler<'_> {
    fn vertex_label(&self, vertex: VertexId) -> String {
        self.0.vertex_str(vertex)
    }

    fn edge_label(&self, edge: EdgeId) -> String {
        self.0.edge_length(edge).to_string()
    }
}

pub struct CoverageGraphLabeler<'g>(&'g Graph);

impl<'g> CoverageGraphLabeler<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self(graph)
    }
}

impl GraphLabeler for CoverageGraphLabeler<'_> {
    fn edge_label(&self, edge: EdgeId) -> String {
        format!(" {{Cov:{:.6}}}", self.0.coverage(edge))
    }
}

#[derive(Default)]
pub struct CompositeLabeler<'a> {
    labelers: Vec<&'a dyn GraphLabeler>,
}

impl<'a> CompositeLabeler<'a> {
    pub fn new(labelers: impl IntoIterator<Item = &'a dyn GraphLabeler>) -> Self {
        Self {
            labelers: labelers.into_iter().collect(),
        }
    }

    pub fn add_labeler(&mut self, labeler: &'a dyn GraphLabeler) {
        self.labelers.push(labeler);
    }

    fn construct_label(&self, label: impl Fn(&dyn GraphLabeler) -> String) -> String {
        self.labelers
            .iter()
            .map(|&other| label(other))
            .filter(|value| !value.is_empty())
            .collect::<Vec<_>>()
            .join("\\n")
    }
}

impl GraphLabeler for CompositeLabeler<'_> {
    fn vertex_label(&self, vertex: VertexId) -> String {
        self.construct_label(|labeler| labeler.vertex_label(vertex))
    }

    fn edge_label(&self, edge: EdgeId) -> String {
        self.construct_label(|labeler| labeler.edge_label(edge))
    }
}

pub struct EdgePosGraphLabeler<'a>(&'a EdgesPositionHandler);

impl<'a> EdgePosGraphLabeler<'a> {
    pub fn new(positions: &'a EdgesPositionHandler) -> Self {
        Self(positions)
    }
}

impl GraphLabeler for EdgePosGraphLabeler<'_> {
    fn edge_label(&self, edge: EdgeId) -> String {
        format!("Positions: {}", self.0.str(edge))
    }
}

pub struct DefaultLabeler<'a> {
    graph: &'a Graph,
    positions: Option<&'a EdgesPositionHandler>,
}

impl<'a> DefaultLabeler<'a> {
    pub fn new(graph: &'a Graph, positions: Option<&'a EdgesPositionHandler>) -> Self {
        Self { graph, positions }
    }
}

impl GraphLabeler for DefaultLabeler<'_> {
    fn vertex_label(&self, vertex: VertexId) -> String {
        vertex.int_id().to_string()
    }

    fn edge_label(&self, edge: EdgeId) -> String {
        let mut label = format!("Id {}\\n", self.graph.edge_str(edge));
        if let Some(positions) = self.positions {
            label.push_str("Positions:\\n");
            label.push_str(&positions.str(edge));
        }
        use std::fmt::Write as _;
        write!(
            label,
            "Len(cov): {}({:.6})",
            self.graph.edge_length(edge),
            self.graph.coverage(edge),
        )
        .expect("formatting a string is infallible");
        label
    }
}
