// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use super::bwa_index::{AlignmentMode, BwaIndex, GraphAligner, RetainAlignments};
use super::sequence_mapper::AbstractSequenceMapper;
use super::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::sequence::Sequence;

pub struct BwaReadMapper<'a> {
    base: AbstractSequenceMapper<'a>,
    pub index: BwaIndex<'a>,
}

impl<'a> BwaReadMapper<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        mode: AlignmentMode,
        retain: RetainAlignments,
    ) -> io::Result<Self> {
        Self::with_aligner(graph, mode, retain, GraphAligner::default())
    }

    pub fn with_aligner(
        graph: &'a PositionGraph,
        mode: AlignmentMode,
        retain: RetainAlignments,
        aligner: GraphAligner,
    ) -> io::Result<Self> {
        Ok(Self {
            base: AbstractSequenceMapper::new(graph),
            index: BwaIndex::with_aligner(graph, mode, retain, aligner)?,
        })
    }
}

impl SequenceMapper for BwaReadMapper<'_> {
    fn map_sequence(&self, sequence: &Sequence, only_simple: bool) -> MappingPath<EdgeId> {
        self.index.align_sequence(sequence, only_simple)
    }

    fn map_read(&self, read: &SingleRead, only_simple: bool) -> MappingPath<EdgeId> {
        self.base.map_read(self, read, only_simple)
    }
}
