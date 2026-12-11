// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::io::reads::header_naming::{make_contig_id, make_contig_id_with_coverage};

use super::id_mapper::IdMapper;

pub type EdgeNamingF<'a> = Box<dyn Fn(&Graph, EdgeId) -> String + 'a>;

pub fn id_naming_f(prefix: impl Into<String>) -> EdgeNamingF<'static> {
    let prefix = prefix.into();
    Box::new(move |_, edge| make_contig_id(edge.int_id() as usize, &prefix))
}

pub fn basic_naming_f(prefix: impl Into<String>) -> EdgeNamingF<'static> {
    let prefix = prefix.into();
    Box::new(move |graph, edge| {
        make_contig_id_with_coverage(
            edge.int_id() as usize,
            graph.edge_length(edge) + graph.k() as usize,
            graph.coverage(edge),
            &prefix,
        )
    })
}

pub fn error_naming_f(_graph: &Graph, edge: EdgeId) -> String {
    panic!("Unknown edge: {}", edge.int_id())
}

pub fn map_naming_f<'a>(
    id_mapper: &'a IdMapper<String>,
    fallback: Option<EdgeNamingF<'a>>,
) -> EdgeNamingF<'a> {
    let fallback = fallback.unwrap_or_else(|| Box::new(error_naming_f));
    Box::new(move |graph, edge| {
        let id = edge.int_id() as usize;
        if !id_mapper.count(id) {
            return fallback(graph, edge);
        }
        id_mapper[id].clone()
    })
}

pub struct CanonicalEdgeHelper<'g, 'n> {
    graph: &'g Graph,
    naming: EdgeNamingF<'n>,
    positive_orientation: String,
    negative_orientation: String,
}

impl<'g, 'n> CanonicalEdgeHelper<'g, 'n> {
    pub fn new(graph: &'g Graph, naming: EdgeNamingF<'n>) -> Self {
        Self::with_orientations(graph, naming, "+", "-")
    }

    pub fn with_orientations(
        graph: &'g Graph,
        naming: EdgeNamingF<'n>,
        positive_orientation: impl Into<String>,
        negative_orientation: impl Into<String>,
    ) -> Self {
        Self {
            graph,
            naming,
            positive_orientation: positive_orientation.into(),
            negative_orientation: negative_orientation.into(),
        }
    }

    pub fn is_canonical(&self, edge: EdgeId) -> bool {
        edge <= self.graph.conjugate_edge(edge)
    }

    pub fn canonical(&self, edge: EdgeId) -> EdgeId {
        if self.is_canonical(edge) {
            edge
        } else {
            self.graph.conjugate_edge(edge)
        }
    }

    pub fn get_orientation(&self, edge: EdgeId) -> &str {
        if self.is_canonical(edge) {
            &self.positive_orientation
        } else {
            &self.negative_orientation
        }
    }

    pub fn edge_orientation_string(&self, edge: EdgeId, delimiter: &str) -> String {
        let mut name = (self.naming)(self.graph, self.canonical(edge));
        name.push_str(delimiter);
        name.push_str(self.get_orientation(edge));
        name
    }

    pub fn edge_string(&self, edge: EdgeId) -> String {
        debug_assert!(self.is_canonical(edge));
        (self.naming)(self.graph, edge)
    }
}
