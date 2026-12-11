// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};

use crate::common::auxiliary_graphs::scaffold_graph::scaffold_graph::{
    ScaffoldEdge, ScaffoldGraph,
};
use crate::common::auxiliary_graphs::scaffold_graph::scaffold_vertex::ScaffoldVertex;

pub struct ScaffoldGraphLabeler<'a, 'g> {
    graph: &'a ScaffoldGraph<'g>,
    additional_vertex_labels: &'a BTreeMap<ScaffoldVertex, String>,
}

impl<'a, 'g> ScaffoldGraphLabeler<'a, 'g> {
    pub fn new(
        graph: &'a ScaffoldGraph<'g>,
        additional_vertex_labels: &'a BTreeMap<ScaffoldVertex, String>,
    ) -> Self {
        Self {
            graph,
            additional_vertex_labels,
        }
    }

    pub fn edge_label(&self, edge: &ScaffoldEdge) -> String {
        format!(
            "ID: {}\\n Weight: {:.6}\\n Lib#: {}",
            edge.get_id(),
            edge.get_weight(),
            edge.get_color()
        )
    }

    pub fn vertex_label(&self, vertex: &ScaffoldVertex) -> String {
        let mut label = format!(
            "ID: {}\\n Len: {}\\n Cov: {:.6}\n",
            self.graph.int_vertex_id(vertex),
            self.graph.vertex_length(vertex),
            self.graph.coverage(vertex),
        );
        if let Some(additional) = self.additional_vertex_labels.get(vertex) {
            label.push_str(additional);
            label.push('\n');
        }
        label
    }
}

pub struct ScaffoldEdgeColorer;

impl ScaffoldEdgeColorer {
    pub fn get_value(&self, edge: &ScaffoldEdge) -> &'static str {
        match edge.get_color() {
            0 => "red",
            1 => "blue",
            2 => "green",
            3 => "magenta",
            4 => "orange",
            5 => "cyan",
            _ => "black",
        }
    }
}

pub struct ScaffoldVertexSetColorer<'a> {
    vertex_set: &'a BTreeSet<ScaffoldVertex>,
}

impl<'a> ScaffoldVertexSetColorer<'a> {
    pub fn new(vertex_set: &'a BTreeSet<ScaffoldVertex>) -> Self {
        Self { vertex_set }
    }

    pub fn get_value(&self, vertex: &ScaffoldVertex) -> &'static str {
        if self.vertex_set.contains(vertex) {
            "white"
        } else {
            "yellow"
        }
    }
}

pub struct ScaffoldGraphVisualizer<'a, 'g> {
    graph: &'a ScaffoldGraph<'g>,
    additional_vertex_labels: &'a BTreeMap<ScaffoldVertex, String>,
}

impl<'a, 'g> ScaffoldGraphVisualizer<'a, 'g> {
    pub fn new(
        graph: &'a ScaffoldGraph<'g>,
        additional_vertex_labels: &'a BTreeMap<ScaffoldVertex, String>,
    ) -> Self {
        Self {
            graph,
            additional_vertex_labels,
        }
    }

    pub fn visualize(
        &self,
        output: &mut (impl Write + ?Sized),
        vertex_colorer: &ScaffoldVertexSetColorer<'_>,
        edge_colorer: &ScaffoldEdgeColorer,
    ) -> io::Result<()> {
        let labeler = ScaffoldGraphLabeler::new(self.graph, self.additional_vertex_labels);
        writeln!(output, "digraph graph_picture {{")?;
        writeln!(output, "node[fontname=<Courier> penwidth=<1.8> ]")?;
        for vertex in self.graph.vertices() {
            writeln!(
                output,
                "vertex_{}[label=\"{}\" ,style=<filled> ,color=<black> ,fillcolor=<{}> ]",
                self.graph.int_vertex_id(vertex),
                labeler.vertex_label(vertex),
                vertex_colorer.get_value(vertex),
            )?;
        }
        for edge in self.graph.edges() {
            writeln!(
                output,
                "vertex_{}->vertex_{}[label=\"{}\" ,color=<{}> ]",
                self.graph.int_vertex_id(edge.get_start()),
                self.graph.int_vertex_id(edge.get_end()),
                labeler.edge_label(edge),
                edge_colorer.get_value(edge),
            )?;
        }
        writeln!(output, "}}")
    }
}
