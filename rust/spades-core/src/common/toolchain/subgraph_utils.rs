// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::common::assembly_graph::{
    components::graph_component::GraphComponent,
    core::graph::{EdgeId, Graph, VertexId},
};
use crate::common::io::{append_suffix, graph::gfa_writer::GfaWriter};

const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

pub struct ComponentExpander<'a> {
    graph: &'a Graph,
}

impl<'a> ComponentExpander<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self { graph }
    }

    fn is_inner_vertex(&self, vertex: VertexId, edges: &BTreeSet<EdgeId>) -> bool {
        self.graph
            .incoming_edges(vertex)
            .any(|edge| edges.contains(&edge))
            && self
                .graph
                .outgoing_edges(vertex)
                .any(|edge| edges.contains(&edge))
    }

    pub fn expand(&self, component: &GraphComponent<'a>) -> GraphComponent<'a> {
        let mut edges = component.edges().clone();
        for &vertex in component.vertices() {
            if self.is_inner_vertex(vertex, component.edges()) {
                edges.extend(self.graph.incident_edges(vertex));
            }
        }
        GraphComponent::from_edges(self.graph, edges, false, "")
    }
}

fn is_dead_end(graph: &Graph, vertex: VertexId) -> bool {
    graph.incoming_edge_count(vertex) == 0 || graph.outgoing_edge_count(vertex) == 0
}

pub fn collect_dead_ends(component: &GraphComponent<'_>, canonical_only: bool) -> Vec<EdgeId> {
    let graph = component.g();
    component
        .edge_iter()
        .filter(|&edge| {
            let conjugate = graph.conjugate_edge(edge);
            assert!(component.contains_edge(conjugate));
            (!canonical_only || edge <= conjugate)
                && (is_dead_end(graph, graph.edge_start(edge))
                    || is_dead_end(graph, graph.edge_end(edge)))
        })
        .collect()
}

pub fn write_component_with_dead_ends(
    component: &GraphComponent<'_>,
    prefix: &Path,
    naming: &dyn Fn(&Graph, EdgeId) -> String,
) -> io::Result<()> {
    let graph = component.g();
    let mut output = BufWriter::new(File::create(append_suffix(prefix, ".gfa"))?);
    GfaWriter::with_naming(graph, &mut output, Box::new(naming))
        .write_segments_and_links_component(component, "SPAdes", PACKAGE_VERSION.trim())?;
    output.flush()?;

    let mut dead_ends = BufWriter::new(File::create(append_suffix(prefix, ".deadends"))?);
    for edge in collect_dead_ends(component, true) {
        writeln!(dead_ends, "{}", naming(graph, edge))?;
    }
    dead_ends.flush()
}
