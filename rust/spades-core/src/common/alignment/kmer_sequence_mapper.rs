// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashMap;
use std::io;
use std::path::Path;

use super::edge_index::EdgeIndex;
use super::sequence_mapper::AbstractSequenceMapper;
use super::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::sequence::Sequence;

/// Chooses the single edge supported by the most short-k-mer hits.
pub struct ShortKmerReadMapper<'a> {
    base: AbstractSequenceMapper<'a>,
    index: EdgeIndex,
    k: u32,
    min_occ: u32,
}

impl<'a> ShortKmerReadMapper<'a> {
    pub const DEFAULT_K: u32 = 31;
    pub const DEFAULT_MIN_OCC: u32 = 2;

    pub fn new(graph: &'a PositionGraph, workdir: &Path, k: u32, min_occ: u32) -> io::Result<Self> {
        Ok(Self {
            base: AbstractSequenceMapper::new(graph),
            index: Self::init(graph, workdir, k)?,
            k,
            min_occ,
        })
    }

    fn init(graph: &PositionGraph, workdir: &Path, k: u32) -> io::Result<EdgeIndex> {
        let index = EdgeIndex::new(workdir);
        index.refill_with_k(graph, k)?;
        Ok(index)
    }
}

impl SequenceMapper for ShortKmerReadMapper<'_> {
    fn map_sequence(&self, sequence: &Sequence, _only_simple: bool) -> MappingPath<EdgeId> {
        let k = self.k as usize;
        if sequence.size() < k {
            return MappingPath::default();
        }

        let index = self.index.view(self.base.graph());
        let mut occurrences = HashMap::<EdgeId, u32>::new();
        let mut kmer: RtSeq = sequence.start_runtime(k);
        kmer >>= b'A';
        for j in k - 1..sequence.size() {
            kmer <<= sequence.get(j);
            let (edge, offset) = index.get(&kmer);
            if offset != EdgeIndex::NOT_FOUND {
                let count = occurrences.entry(edge).or_default();
                *count = count.wrapping_add(1);
            }
        }
        if occurrences.is_empty() {
            return MappingPath::default();
        }

        let mut occurrences: Vec<_> = occurrences.into_iter().collect();
        occurrences.sort_unstable_by(|(edge_a, count_a), (edge_b, count_b)| {
            count_b.cmp(count_a).then_with(|| edge_a.cmp(edge_b))
        });
        let (edge, count) = occurrences[0];
        if count < self.min_occ {
            return MappingPath::default();
        }
        MappingPath::from_pair(edge, MappingRange::default())
    }

    fn map_read(&self, read: &SingleRead, only_simple: bool) -> MappingPath<EdgeId> {
        self.base.map_read(self, read, only_simple)
    }
}
