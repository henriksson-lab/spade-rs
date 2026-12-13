// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Read, Write};
use std::ops::{AddAssign, Index, IndexMut};
use std::sync::{Mutex, RwLock};

use crate::common::alignment::sequence_mapper_notifier::{
    MapLibBase, MapLibFunc, SequenceMapperListener, prepare_mapping,
};
use crate::common::assembly_graph::{
    core::{
        debruijn_data::DeBruijnDataMaster,
        graph::{EdgeId, Graph},
        graph_core::GraphCore,
    },
    paths::mapping_path::MappingPath,
};
use crate::common::io::{
    binary::Serializer,
    dataset_support::read_converter::single_binary_readers,
    reads::single_read::{SingleRead, SingleReadSeq},
};
use crate::common::modules::simplification::compressor::Compressor;
use crate::common::pipeline::{
    graph_pack::GraphPack,
    graph_pack_helpers::ensure_basic_mapping,
    sequence_mapper_gp_api::mapper_instance,
    stage::{AssemblyStage, SavesPolicy},
};
use crate::common::sequence::sequence::Sequence;
use crate::common::stages::construction::ConstructionContext;

type MismatchGraph = GraphCore<DeBruijnDataMaster>;
type EdgeStatistics = BTreeMap<EdgeId, MismatchEdgeInfo>;
type MismatchCandidates = BTreeMap<EdgeId, BTreeSet<u32>>;

#[derive(Clone, Copy, Debug, Default)]
struct NuclCount([usize; 4]);

impl Index<usize> for NuclCount {
    type Output = usize;

    fn index(&self, nucl: usize) -> &Self::Output {
        &self.0[nucl]
    }
}

impl IndexMut<usize> for NuclCount {
    fn index_mut(&mut self, nucl: usize) -> &mut Self::Output {
        &mut self.0[nucl]
    }
}

impl AddAssign<&Self> for NuclCount {
    fn add_assign(&mut self, other: &Self) {
        for (total, count) in self.0.iter_mut().zip(other.0) {
            *total += count;
        }
    }
}

impl Serializer for NuclCount {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.0.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self(<[usize; 4]>::read(stream)?))
    }
}

#[derive(Clone, Debug, Default)]
struct MismatchEdgeInfo {
    info: BTreeMap<u32, NuclCount>,
}

impl MismatchEdgeInfo {
    fn position(&self, position: usize) -> NuclCount {
        self.info
            .get(&(position as u32))
            .copied()
            .unwrap_or_default()
    }

    fn increment(&mut self, position: u32, nucl: usize) {
        self.info.entry(position).or_default()[nucl] += 1;
    }

    fn clear_values(&mut self) {
        for count in self.info.values_mut() {
            *count = NuclCount::default();
        }
    }
}

impl AddAssign<&Self> for MismatchEdgeInfo {
    fn add_assign(&mut self, other: &Self) {
        for (&position, count) in &other.info {
            *self.info.entry(position).or_default() += count;
        }
    }
}

impl Serializer for MismatchEdgeInfo {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.info.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            info: BTreeMap::read(stream)?,
        })
    }
}

struct MismatchStatistics<'g> {
    graph: &'g MismatchGraph,
    statistics: Mutex<EdgeStatistics>,
    statistics_buffers: RwLock<Vec<Mutex<EdgeStatistics>>>,
    candidates: MismatchCandidates,
}

impl<'g> MismatchStatistics<'g> {
    fn new(pack: &'g GraphPack) -> Self {
        Self {
            graph: &pack.graph,
            statistics: Mutex::new(BTreeMap::new()),
            statistics_buffers: RwLock::new(Vec::new()),
            candidates: Self::collect_potential_mismatches(pack),
        }
    }

    fn collect_potential_mismatches(pack: &GraphPack) -> MismatchCandidates {
        let mut candidates = MismatchCandidates::new();
        let index = pack.edge_index.view(&pack.graph);
        let substitutions = pack.kmer_mapper.view();
        for (from, to) in substitutions.iter() {
            let (edge, position) = index.get(&to);
            if position > u32::MAX as usize {
                continue;
            }
            let mut count = 0;
            let mut quarters = [0; 4];
            let length = from.size();
            for i in 0..length {
                if from.get(i) != to.get(i) {
                    count += 1;
                    quarters[4 * i / length] += 1;
                }
            }
            if count == 0
                || count > length / 3
                || quarters[0] > length / 6
                || quarters[3] > length / 6
            {
                continue;
            }
            let positions = candidates.entry(edge).or_default();
            for i in 0..length {
                if from.get(i) != to.get(i) {
                    positions.insert((position + i) as u32);
                }
            }
        }
        candidates
    }

    fn process_single_read_impl(
        &self,
        thread_index: usize,
        sequence: impl FnOnce() -> Sequence,
        path: &MappingPath<EdgeId>,
    ) {
        if path.size() != 1 {
            return;
        }
        let edge = path.edge_at(0);
        let mapping = path.mapping_at(0);
        if mapping.initial_range.size() != mapping.mapped_range.size() {
            return;
        }
        let Some(candidates) = self.candidates.get(&edge) else {
            return;
        };
        let read = sequence();
        let edge_sequence = self.graph.edge_data(edge).nucls();
        let k = self.graph.master().k() as usize;
        let read_start = mapping.initial_range.start_pos;
        let edge_start = mapping.mapped_range.start_pos;
        let length = mapping.initial_range.size() + k;
        if length > read.size().saturating_sub(read_start)
            || length > edge_sequence.size().saturating_sub(edge_start)
        {
            return;
        }

        let mut count = 0;
        for i in 0..length {
            count += usize::from(read.get(read_start + i) != edge_sequence.get(edge_start + i));
        }
        if count > k / 3 {
            return;
        }

        let buffers = self
            .statistics_buffers
            .read()
            .expect("mismatch buffer list lock poisoned");
        let mut buffer = buffers[thread_index]
            .lock()
            .expect("mismatch buffer lock poisoned");
        for i in 0..length {
            let position = edge_start + i;
            if let Ok(position) = u32::try_from(position) {
                if candidates.contains(&position) {
                    buffer
                        .entry(edge)
                        .or_default()
                        .increment(position, usize::from(read.get(read_start + i)));
                }
            }
        }
    }

    fn merge(&self, other: &mut EdgeStatistics) {
        let mut statistics = self
            .statistics
            .lock()
            .expect("mismatch statistics lock poisoned");
        for (&edge, info) in other {
            *statistics.entry(edge).or_default() += &*info;
            info.clear_values();
        }
    }

    fn into_statistics(self) -> EdgeStatistics {
        self.statistics
            .into_inner()
            .expect("mismatch statistics lock poisoned")
    }
}

impl SequenceMapperListener for MismatchStatistics<'_> {
    fn start_process_library(&self, threads_count: usize) {
        let statistics = self
            .statistics
            .lock()
            .expect("mismatch statistics lock poisoned");
        let buffers = (0..threads_count)
            .map(|_| Mutex::new(statistics.clone()))
            .collect();
        drop(statistics);
        *self
            .statistics_buffers
            .write()
            .expect("mismatch buffer list lock poisoned") = buffers;
    }

    fn stop_process_library(&self) {
        self.statistics_buffers
            .write()
            .expect("mismatch buffer list lock poisoned")
            .clear();
    }

    fn process_single_read(
        &self,
        thread_index: usize,
        read: &SingleRead,
        path: &MappingPath<EdgeId>,
    ) {
        self.process_single_read_impl(thread_index, || read.sequence(false), path);
    }

    fn process_single_read_seq(
        &self,
        thread_index: usize,
        read: &SingleReadSeq,
        path: &MappingPath<EdgeId>,
    ) {
        self.process_single_read_impl(thread_index, || read.sequence(), path);
    }

    fn merge_buffer(&self, thread_index: usize) {
        let buffers = self
            .statistics_buffers
            .read()
            .expect("mismatch buffer list lock poisoned");
        let mut buffer = buffers[thread_index]
            .lock()
            .expect("mismatch buffer lock poisoned");
        self.merge(&mut buffer);
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.statistics
            .lock()
            .expect("mismatch statistics lock poisoned")
            .write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        let loaded = EdgeStatistics::read(stream)?;
        *self
            .statistics
            .lock()
            .expect("mismatch statistics lock poisoned") = loaded;
        Ok(())
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let mut incoming = EdgeStatistics::read(stream)?;
        self.merge(&mut incoming);
        Ok(())
    }
}

pub struct MismatchShallNotPass<'m> {
    process_library: &'m dyn MapLibBase,
    relative_threshold: f64,
    num_readers: usize,
}

impl<'m> MismatchShallNotPass<'m> {
    pub fn new(
        process_library: &'m dyn MapLibBase,
        relative_threshold: f64,
        num_readers: usize,
    ) -> Self {
        assert!(relative_threshold >= 1.0);
        Self {
            process_library,
            relative_threshold,
            num_readers,
        }
    }

    fn correct_nucl(graph: &mut Graph, mut edge: EdgeId, position: usize, nucl: u8) -> EdgeId {
        let k = graph.k() as usize;
        assert!(position >= k);
        if position + 1 < graph.edge_length(edge) {
            (edge, _) = graph.split_edge(edge, position + 1);
        }
        let mut mismatch = edge;
        if position > k {
            (edge, mismatch) = graph.split_edge(edge, position - k);
        }
        let sequence = graph.edge_nucls(mismatch);
        assert_ne!(nucl, sequence.get(k));
        let corrected = &(&sequence.subseq(0, k) + &Sequence::from_sequence(&[nucl][..], false))
            + &sequence.subseq(k + 1, 2 * k + 1);
        let start = graph.edge_start(mismatch);
        let end = graph.edge_end(mismatch);
        let corrected_edge = graph.add_sequence_edge(start, end, &corrected);
        let glued = graph.glue_edges(mismatch, corrected_edge);
        if position > k { edge } else { glued }
    }

    fn correct_nucls(graph: &mut Graph, mut edge: EdgeId, mismatches: &[(usize, u8)]) -> EdgeId {
        if mismatches.is_empty() {
            return edge;
        }
        for &(position, nucl) in mismatches.iter().rev() {
            edge = Self::correct_nucl(graph, edge, position, nucl);
        }
        let end = graph.edge_end(edge);
        let compressed = Compressor::new(true).compress_vertex_edge_id(graph, end);
        if compressed == EdgeId::NONE {
            edge
        } else {
            compressed
        }
    }

    fn find_mismatches(
        &self,
        graph: &Graph,
        edge: EdgeId,
        statistics: &MismatchEdgeInfo,
    ) -> Vec<(usize, u8)> {
        let k = graph.k() as usize;
        let edge_length = graph.edge_length(edge);
        let sequence = graph.edge_nucls(edge);
        let mut result = Vec::new();
        let mut position = k;
        while position < edge_length {
            let counts = statistics.position(position);
            let mut best = 0;
            for nucl in 1..4 {
                if counts[nucl] > counts[best] {
                    best = nucl;
                }
            }
            let reference = usize::from(sequence.get(position));
            if counts[best] as f64 > self.relative_threshold * counts[reference] as f64 + 1.0 {
                result.push((position, best as u8));
                position += k;
            }
            position += 1;
        }
        result
    }

    fn correct_edge(
        &self,
        graph: &mut Graph,
        edge: EdgeId,
        statistics: &MismatchEdgeInfo,
    ) -> usize {
        let mismatches = self.find_mismatches(graph, edge, statistics);
        Self::correct_nucls(graph, edge, &mismatches);
        mismatches.len()
    }

    fn correct_all_edges(&self, graph: &mut Graph, statistics: &EdgeStatistics) -> usize {
        let mut conjugate_fix = BTreeSet::new();
        for edge in graph.edges() {
            if !conjugate_fix.contains(&graph.conjugate_edge(edge)) {
                conjugate_fix.insert(edge);
            }
        }
        let mut corrected = 0;
        for edge in conjugate_fix {
            if let Some(stats) = statistics.get(&edge) {
                if graph.contains_edge(edge)
                    && !graph.related_vertices(graph.edge_start(edge), graph.edge_end(edge))
                {
                    corrected += self.correct_edge(graph, edge, stats);
                }
            }
        }
        corrected
    }

    fn parallel_stop_mismatch_iteration<C: ConstructionContext>(
        &self,
        context: &mut C,
    ) -> io::Result<usize> {
        let pack = context.graph_pack();
        let statistics = MismatchStatistics::new(pack);
        let mapper = mapper_instance(pack);
        for library in context.launch_info().dataset.reads.libraries() {
            if library.is_mismatch_correctable() {
                let mut streams = prepare_mapping(
                    self.process_library,
                    single_binary_readers(library, true, true, self.num_readers),
                )?;
                self.process_library
                    .map_single_seq(&[&statistics], &mapper, &mut streams)?;
            }
        }
        let statistics = statistics.into_statistics();
        Ok(self.correct_all_edges(&mut context.graph_pack_mut().graph, &statistics))
    }

    pub fn parallel_stop_all_mismatches<C: ConstructionContext>(
        &self,
        context: &mut C,
        max_iterations: usize,
    ) -> io::Result<usize> {
        let mut corrected = 0;
        for _ in 0..max_iterations {
            let last = self.parallel_stop_mismatch_iteration(context)?;
            corrected += last;
            if last == 0 {
                break;
            }
        }
        Ok(corrected)
    }
}

#[derive(Default)]
pub struct MismatchCorrection;

impl<C: ConstructionContext> AssemblyStage<C> for MismatchCorrection {
    fn name(&self) -> &str {
        "Mismatch Correction"
    }
    fn id(&self) -> &str {
        "mismatch_correction"
    }
    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        ensure_basic_mapping(context.graph_pack_mut(), true)?;
        let corrected = MismatchShallNotPass::new(&MapLibFunc, 2.0, 0)
            .parallel_stop_all_mismatches(context, 1)?;
        if context.launch_info().stage_diagnostics {
            eprintln!("Corrected {corrected} nucleotides");
        }
        Ok(())
    }
}
