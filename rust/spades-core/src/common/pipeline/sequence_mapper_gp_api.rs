// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::alignment::{edge_index::EdgeIndex, sequence_mapper::BasicSequenceMapper};

use super::graph_pack::GraphPack;

pub fn mapper_instance(pack: &GraphPack) -> BasicSequenceMapper<'_> {
    mapper_instance_with_index(pack, &pack.edge_index)
}

pub fn mapper_instance_with_index<'a>(
    pack: &'a GraphPack,
    index: &'a EdgeIndex,
) -> BasicSequenceMapper<'a> {
    BasicSequenceMapper::new(&pack.graph, index, &pack.kmer_mapper, true)
}
