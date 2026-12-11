// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::io::utils::{
    edge_namer::{EdgeNamingF, id_naming_f, map_naming_f},
    id_mapper::IdMapper,
};

pub struct EdgeLabelHelper {
    id_mapper: Option<IdMapper<String>>,
}

impl EdgeLabelHelper {
    pub fn new(id_mapper: Option<IdMapper<String>>) -> Self {
        Self { id_mapper }
    }

    pub fn edge_naming_f(&self) -> EdgeNamingF<'_> {
        match &self.id_mapper {
            Some(mapper) => map_naming_f(mapper, None),
            None => id_naming_f(""),
        }
    }

    pub fn label(&self, edge: EdgeId) -> String {
        match &self.id_mapper {
            Some(mapper) => mapper[edge.int_id() as usize].clone(),
            None => edge.int_id().to_string(),
        }
    }

    pub fn edge(&self, graph: &Graph, label: &str) -> Option<EdgeId> {
        if let Some(mapper) = &self.id_mapper {
            let edge = EdgeId::new(mapper.find_index(label)? as u64);
            (graph.contains_edge(edge) && edge <= graph.conjugate_edge(edge)).then_some(edge)
        } else {
            let edge = EdgeId::new(label.parse().ok()?);
            graph.contains_edge(edge).then_some(edge)
        }
    }
}
