// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::Arc;

use super::edge_index::{EdgeIndex, EdgeIndexView};
use super::kmer_mapper::{KmerMapper, KmerMapperView};
use super::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::core::graph_core::{EdgeId, VertexId};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange, Path};
use crate::common::assembly_graph::paths::path_processor::{PathStorageCallback, process_paths};
use crate::common::io::reads::single_read::SingleRead;
use crate::common::sequence::range::Range;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::sequence::Sequence;

pub fn conjugate_mapping(
    graph: &PositionGraph,
    mapping: &MappingPath<EdgeId>,
    sequence_length: usize,
) -> MappingPath<EdgeId> {
    let mut answer = MappingPath::default();
    for i in (0..mapping.size()).rev() {
        let (edge, range) = mapping.get(i).expect("mapping index in bounds");
        answer.push_back(
            graph.conjugate_edge(edge),
            MappingRange::new(
                range
                    .initial_range
                    .invert(sequence_length - graph.master().k() as usize),
                range.mapped_range.invert(graph.edge_length(edge)),
            ),
        );
    }
    answer
}

pub struct AbstractSequenceMapper<'a> {
    graph: &'a PositionGraph,
}

impl<'a> AbstractSequenceMapper<'a> {
    pub fn new(graph: &'a PositionGraph) -> Self {
        Self { graph }
    }

    pub fn graph(&self) -> &'a PositionGraph {
        self.graph
    }

    pub fn map_read(
        &self,
        mapper: &(impl SequenceMapper + ?Sized),
        read: &SingleRead,
        only_simple: bool,
    ) -> MappingPath<EdgeId> {
        let sequence = read.get_sequence_string();
        let mut left = 0;
        let mut right = 0;
        let mut result = MappingPath::default();
        for (i, &base) in sequence.iter().enumerate() {
            if base == b'N' {
                if right > left {
                    let segment = Sequence::from_sequence(&sequence[left..right], false);
                    result.join(&mapper.map_sequence(&segment, false), left as i32);
                }
                left = i + 1;
                right = i + 1;
            } else {
                right += 1;
            }
        }
        if right > left {
            let segment = Sequence::from_sequence(&sequence[left..right], false);
            result.join(&mapper.map_sequence(&segment, false), left as i32);
        }
        if only_simple && result.size() > 1 {
            return MappingPath::default();
        }
        result
    }
}

type ProcessingFn<'a> =
    dyn Fn(&MappingPath<EdgeId>, usize) -> MappingPath<EdgeId> + Send + Sync + 'a;

pub struct DelegatingSequenceMapper<'a> {
    inner_mapper: Arc<dyn SequenceMapper + Send + 'a>,
    processing_f: Box<ProcessingFn<'a>>,
}

impl<'a> DelegatingSequenceMapper<'a> {
    pub fn new(
        inner_mapper: Arc<dyn SequenceMapper + Send + 'a>,
        processing_f: impl Fn(&MappingPath<EdgeId>, usize) -> MappingPath<EdgeId> + Send + Sync + 'a,
    ) -> Self {
        Self {
            inner_mapper,
            processing_f: Box::new(processing_f),
        }
    }
}

impl SequenceMapper for DelegatingSequenceMapper<'_> {
    fn map_sequence(&self, sequence: &Sequence, only_simple: bool) -> MappingPath<EdgeId> {
        (self.processing_f)(
            &self.inner_mapper.map_sequence(sequence, only_simple),
            sequence.size(),
        )
    }

    fn map_read(&self, read: &SingleRead, only_simple: bool) -> MappingPath<EdgeId> {
        (self.processing_f)(&self.inner_mapper.map_read(read, only_simple), read.size())
    }
}

pub fn spurious_mapping_filter(
    _graph: &PositionGraph,
    mapping_path: &MappingPath<EdgeId>,
    read_length: usize,
    max_range: usize,
    min_flank: usize,
) -> bool {
    if mapping_path.size() != 1 {
        return true;
    }
    let read_range = mapping_path.get(0).expect("one mapping").1.initial_range;
    if read_range.size() <= max_range
        && read_range.start_pos >= min_flank
        && read_range.end_pos + min_flank <= read_length
    {
        return false;
    }
    true
}

pub fn check_contiguous(graph: &PositionGraph, path: &[EdgeId]) -> bool {
    for pair in path.windows(2) {
        if graph.edge_end(pair[0]) != graph.edge_start(pair[1]) {
            return false;
        }
    }
    true
}

pub struct MappingPathFixer<'a> {
    graph: &'a PositionGraph,
}

impl<'a> MappingPathFixer<'a> {
    pub const LENGTH_BOUND_DEFAULT: usize = 70;

    pub fn new(graph: &'a PositionGraph) -> Self {
        Self { graph }
    }

    pub fn try_fix_path(&self, path: &Path<EdgeId>, length_bound: usize) -> Path<EdgeId> {
        Path::new(
            self.try_fix_edges(path.sequence(), length_bound),
            path.start_pos(),
            path.end_pos(),
        )
    }

    pub fn try_fix_edges(&self, edges: &[EdgeId], length_bound: usize) -> Vec<EdgeId> {
        let Some(&first) = edges.first() else {
            return Vec::new();
        };
        let mut answer = vec![first];
        for pair in edges.windows(2) {
            let end = self.graph.edge_end(pair[0]);
            let next_start = self.graph.edge_start(pair[1]);
            if end != next_start {
                answer.extend(self.try_close_gap(end, next_start, length_bound));
            }
            answer.push(pair[1]);
        }
        answer
    }

    pub fn delete_same_edges(&self, edges: &[EdgeId]) -> Vec<EdgeId> {
        let Some(&first) = edges.first() else {
            return Vec::new();
        };
        let mut result = vec![first];
        for &edge in &edges[1..] {
            if result.last() != Some(&edge) {
                result.push(edge);
            }
        }
        result
    }

    pub fn delete_same_edges_from_path(&self, path: &Path<EdgeId>) -> Path<EdgeId> {
        Path::new(
            self.delete_same_edges(path.sequence()),
            path.start_pos(),
            path.end_pos(),
        )
    }

    pub fn try_close_gap(&self, from: VertexId, to: VertexId, length_bound: usize) -> Vec<EdgeId> {
        if from == to {
            return Vec::new();
        }
        let mut path_store = PathStorageCallback::new(self.graph);
        process_paths(
            self.graph,
            0,
            length_bound,
            from,
            to,
            &mut path_store,
            usize::MAX,
        );
        path_store.paths().first().cloned().unwrap_or_default()
    }
}

pub struct ReadPathFinder<'a> {
    graph: &'a PositionGraph,
    path_fixer: MappingPathFixer<'a>,
    skip_unfixed: bool,
    max_gap_fill: usize,
}

impl<'a> ReadPathFinder<'a> {
    pub fn new(graph: &'a PositionGraph, skip_unfixed: bool, max_gap_fill: usize) -> Self {
        Self {
            graph,
            path_fixer: MappingPathFixer::new(graph),
            skip_unfixed,
            max_gap_fill,
        }
    }

    pub fn find_detailed_read_path(&self, mapping_path: &MappingPath<EdgeId>) -> Path<EdgeId> {
        if mapping_path.size() == 0 {
            return Path::default();
        }
        let fixed_path = self
            .path_fixer
            .delete_same_edges_from_path(&mapping_path.path());
        let fixed_path = self.path_fixer.try_fix_path(&fixed_path, self.max_gap_fill);
        if !check_contiguous(self.graph, fixed_path.sequence()) && self.skip_unfixed {
            return Path::default();
        }
        fixed_path
    }

    pub fn find_read_path(&self, mapping_path: &MappingPath<EdgeId>) -> Vec<EdgeId> {
        self.find_detailed_read_path(mapping_path)
            .sequence()
            .to_vec()
    }
}

pub struct BasicSequenceMapper<'a> {
    base: AbstractSequenceMapper<'a>,
    index: &'a EdgeIndex,
    kmer_mapper: &'a KmerMapper,
    k: usize,
    optimization_on: bool,
}

impl<'a> BasicSequenceMapper<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        index: &'a EdgeIndex,
        kmer_mapper: &'a KmerMapper,
        optimization_on: bool,
    ) -> Self {
        Self {
            base: AbstractSequenceMapper::new(graph),
            index,
            kmer_mapper,
            k: graph.master().k() as usize + 1,
            optimization_on,
        }
    }

    fn find_kmer(
        &self,
        index: &EdgeIndexView<'_>,
        kmer: &RtSeq,
        kmer_pos: usize,
        passed: &mut Vec<EdgeId>,
        range_mappings: &mut Vec<MappingRange>,
    ) -> bool {
        let (edge, offset) = index.get(kmer);
        if offset == EdgeIndex::NOT_FOUND {
            return false;
        }
        if let Some(last) = range_mappings.last_mut() {
            if passed.last() == Some(&edge)
                && kmer_pos == last.initial_range.end_pos
                && offset + 1 >= last.mapped_range.end_pos
            {
                last.initial_range.end_pos = kmer_pos + 1;
                last.mapped_range.end_pos = offset + 1;
                return true;
            }
        }
        passed.push(edge);
        range_mappings.push(MappingRange::new(
            Range::new(kmer_pos, kmer_pos + 1),
            Range::new(offset, offset + 1),
        ));
        true
    }

    fn try_thread(
        &self,
        kmer: &RtSeq,
        kmer_pos: usize,
        passed: &mut Vec<EdgeId>,
        range_mappings: &mut Vec<MappingRange>,
    ) -> bool {
        let graph = self.base.graph();
        let last_edge = *passed.last().expect("threading follows a mapped k-mer");
        let last_range = range_mappings
            .last_mut()
            .expect("threading follows a mapping");
        let end_pos = last_range.mapped_range.end_pos;
        if end_pos < graph.edge_length(last_edge) {
            let seq = graph.edge_data(last_edge).nucls();
            if seq.get(end_pos + self.k - 1) == kmer.get(self.k - 1) {
                last_range.initial_range.end_pos += 1;
                last_range.mapped_range.end_pos += 1;
                return true;
            }
        } else {
            let vertex = graph.edge_end(last_edge);
            if !self.optimization_on && graph.outgoing_edge_count(vertex) > 1 {
                return false;
            }
            for edge in graph.outgoing_edges(vertex) {
                let seq = graph.edge_data(edge).nucls();
                if seq.get(self.k - 1) == kmer.get(self.k - 1) {
                    passed.push(edge);
                    range_mappings.push(MappingRange::new(
                        Range::new(kmer_pos, kmer_pos + 1),
                        Range::new(0, 1),
                    ));
                    return true;
                }
            }
        }
        false
    }

    fn process_kmer(
        &self,
        index: &EdgeIndexView<'_>,
        mapper: &KmerMapperView<'_>,
        kmer: &RtSeq,
        kmer_pos: usize,
        passed_edges: &mut Vec<EdgeId>,
        range_mapping: &mut Vec<MappingRange>,
        try_thread: bool,
    ) -> bool {
        if try_thread {
            if !self.try_thread(kmer, kmer_pos, passed_edges, range_mapping) {
                self.find_kmer(
                    index,
                    &mapper.substitute(kmer),
                    kmer_pos,
                    passed_edges,
                    range_mapping,
                );
                return false;
            }
            return true;
        }

        if mapper.can_substitute(kmer) {
            self.find_kmer(
                index,
                &mapper.substitute(kmer),
                kmer_pos,
                passed_edges,
                range_mapping,
            );
            return false;
        }
        self.find_kmer(index, kmer, kmer_pos, passed_edges, range_mapping)
    }
}

impl SequenceMapper for BasicSequenceMapper<'_> {
    fn map_sequence(&self, sequence: &Sequence, only_simple: bool) -> MappingPath<EdgeId> {
        let mut passed_edges = Vec::new();
        let mut range_mapping = Vec::new();
        if sequence.size() < self.k {
            return MappingPath::default();
        }

        let index = self.index.view(self.base.graph());
        let mapper = self.kmer_mapper.view();
        let mut kmer: RtSeq = sequence.start_runtime(self.k);
        let mut try_thread = self.process_kmer(
            &index,
            &mapper,
            &kmer,
            0,
            &mut passed_edges,
            &mut range_mapping,
            false,
        );
        for i in self.k..sequence.size() {
            kmer <<= sequence.get(i);
            try_thread = self.process_kmer(
                &index,
                &mapper,
                &kmer,
                i - self.k + 1,
                &mut passed_edges,
                &mut range_mapping,
                try_thread,
            );
            if only_simple && passed_edges.len() > 1 {
                return MappingPath::default();
            }
        }
        MappingPath::from_parts(passed_edges, range_mapping)
    }

    fn map_read(&self, read: &SingleRead, only_simple: bool) -> MappingPath<EdgeId> {
        self.base.map_read(self, read, only_simple)
    }
}
