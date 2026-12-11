// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;

use crate::common::assembly_graph::core::graph::VertexId;

use super::printing_parameter_storage::{MapParameterStorage, ParameterStorage};

pub trait VertexLinker: ParameterStorage<VertexId, String> {}

impl<T: ParameterStorage<VertexId, String>> VertexLinker for T {}

pub struct MapVertexLinker(MapParameterStorage<VertexId, String>);

impl MapVertexLinker {
    pub fn new(links: BTreeMap<VertexId, String>) -> Self {
        Self(MapParameterStorage::with_map(links, String::new()))
    }
}

impl Default for MapVertexLinker {
    fn default() -> Self {
        Self::new(BTreeMap::new())
    }
}

impl ParameterStorage<VertexId, String> for MapVertexLinker {
    fn get_value(&self, vertex: VertexId) -> String {
        self.0.get_value(vertex)
    }
}

#[derive(Default)]
pub struct EmptyGraphLinker;

impl ParameterStorage<VertexId, String> for EmptyGraphLinker {
    fn get_value(&self, _: VertexId) -> String {
        String::new()
    }
}
