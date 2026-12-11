// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::sequence::Sequence;

pub trait SequenceMapper: Sync {
    fn map_sequence(&self, sequence: &Sequence, only_simple: bool) -> MappingPath<EdgeId>;

    fn map_read(&self, read: &SingleRead, only_simple: bool) -> MappingPath<EdgeId>;
}
