// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::core::graph::VertexId;

use super::{
    contracted_graph::ContractedGraph, contracted_graph_builder::SubgraphContractedGraphFactory,
};

pub struct ContractedGraphFactoryHelper;

impl ContractedGraphFactoryHelper {
    pub fn extract_contracted_subgraph<'g>(
        &self,
        other: &ContractedGraph<'g>,
        vertices: &BTreeSet<VertexId>,
    ) -> ContractedGraph<'g> {
        SubgraphContractedGraphFactory::new(other, vertices).construct()
    }
}
