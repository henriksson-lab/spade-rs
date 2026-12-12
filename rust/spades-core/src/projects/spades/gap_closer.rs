// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::io::{self, Read, Write};
use std::sync::Mutex;
use std::thread;

use crate::common::alignment::{
    edge_index::EdgeIndex,
    sequence_mapper_fwd::SequenceMapper,
    sequence_mapper_notifier::{
        MapLibBase, MapLibFunc, SequenceMapperListener, SequenceMapperNotifier, prepare_mapping,
    },
};
use crate::common::assembly_graph::{
    core::{
        debruijn_data::DeBruijnDataMaster,
        graph::{EdgeId, Graph},
        graph_core::GraphCore,
        graph_iterators::IterationHelper,
        observable_graph::HandlerId,
    },
    paths::mapping_path::MappingPath,
    stats::picture_dump::InfoPrinterPos,
};
use crate::common::configs::config_common::InfoTree;
use crate::common::io::{
    dataset_support::read_converter::paired_binary_readers,
    reads::{
        io_helper::BinaryPairedStreams,
        paired_read::{PairedRead, PairedReadSeq},
    },
};
use crate::common::library::library_fwd::LibraryType;
use crate::common::math::xmath;
use crate::common::modules::simplification::compressor::compress_all_vertices;
use crate::common::paired_info::{
    concurrent_pair_info_buffer::ConcurrentClusteredPairedInfoBuffer, index_point::Point,
    paired_info::PairedInfoIndex, paired_info_buffer::conjugate_pair,
};
use crate::common::pipeline::{
    sequence_mapper_gp_api::mapper_instance_with_index,
    stage::{AssemblyStage, SavesPolicy},
};
use crate::common::sequence::sequence::Sequence;
use crate::common::stages::construction::ConstructionContext;
use crate::common::utils::perf::serial_time_trace::scope;

type GapGraph = GraphCore<DeBruijnDataMaster>;
type TipMap = BTreeMap<EdgeId, EdgeId>;

fn prepare_edges<T: Default + Send>(
    graph: &GapGraph,
    threads: usize,
    collect: impl Fn(&mut T, EdgeId) + Sync,
    merge: impl Fn(&mut T, T),
) -> T {
    let mut result = T::default();
    if threads > 1 {
        let ranges = IterationHelper::<_, EdgeId>::new(graph).ranges(threads);
        if ranges.len() > 1 {
            let mut ranges = ranges.into_iter();
            let first = ranges
                .next()
                .expect("gap preparation has at least one range");
            let collect = &collect;
            thread::scope(|scope| {
                let workers: Vec<_> = ranges
                    .map(|range| {
                        scope.spawn(move || {
                            let mut local = T::default();
                            for edge in range {
                                collect(&mut local, edge);
                            }
                            local
                        })
                    })
                    .collect();
                for edge in first {
                    collect(&mut result, edge);
                }
                for worker in workers {
                    merge(&mut result, worker.join().expect("gap preparation worker"));
                }
            });
            return result;
        }
    }
    for edge in graph.edges() {
        collect(&mut result, edge);
    }
    result
}

fn record_tip(out_tips: &mut TipMap, edge: EdgeId, tip: EdgeId) {
    // The serial scan visits tips in ascending edge ID order.
    let previous = out_tips.entry(edge).or_insert(tip);
    *previous = (*previous).min(tip);
}

#[derive(Clone, Copy, Debug)]
pub struct GapClosingConfig {
    pub minimal_intersection: usize,
    pub before_raw_simplify: bool,
    pub before_simplify: bool,
    pub after_simplify: bool,
    pub weight_threshold: f64,
    pub max_dist_to_tip: usize,
    pub avoid_rc_connections: bool,
}

impl Default for GapClosingConfig {
    fn default() -> Self {
        Self {
            minimal_intersection: 10,
            before_raw_simplify: true,
            before_simplify: false,
            after_simplify: true,
            weight_threshold: 2.0,
            max_dist_to_tip: 5000,
            avoid_rc_connections: true,
        }
    }
}

impl GapClosingConfig {
    pub fn load(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut config = Self::default();
        config.apply_overlay(base)?;
        for overlay in overlays {
            config.apply_overlay(overlay)?;
        }
        Ok(config)
    }

    pub fn apply_overlay(&mut self, tree: &InfoTree) -> io::Result<()> {
        if let Some(value) = tree.get_optional("gap_closer.minimal_intersection")? {
            self.minimal_intersection = value;
        }
        if let Some(value) = tree.get_optional("gap_closer.before_raw_simplify")? {
            self.before_raw_simplify = value;
        }
        if let Some(value) = tree.get_optional("gap_closer.before_simplify")? {
            self.before_simplify = value;
        }
        if let Some(value) = tree.get_optional("gap_closer.after_simplify")? {
            self.after_simplify = value;
        }
        if let Some(value) = tree.get_optional("gap_closer.weight_threshold")? {
            self.weight_threshold = value;
        }
        if let Some(value) = tree.get_optional("gap_closer.max_dist_to_tip")? {
            self.max_dist_to_tip = value;
        }
        if let Some(value) = tree.get_optional("avoid_rc_connections")? {
            self.avoid_rc_connections = value;
        }
        Ok(())
    }
}

struct GapCloserPairedIndexFiller<'g> {
    graph: &'g GapGraph,
    paired_index: Mutex<PairedInfoIndex>,
    buffer: ConcurrentClusteredPairedInfoBuffer,
    out_tip_map: TipMap,
}

impl<'g> GapCloserPairedIndexFiller<'g> {
    fn new(graph: &'g GapGraph, out_tip_map: TipMap) -> Self {
        Self {
            graph,
            paired_index: Mutex::new(PairedInfoIndex::new()),
            buffer: ConcurrentClusteredPairedInfoBuffer::new(),
            out_tip_map,
        }
    }

    fn process_pair(&self, first: &MappingPath<EdgeId>, second: &MappingPath<EdgeId>) {
        for edge in first.simple_path() {
            let Some(&out_tip) = self.out_tip_map.get(edge) else {
                continue;
            };
            for &edge in second.simple_path() {
                let Some(&in_tip) = self.out_tip_map.get(&self.graph.conjugate_edge(edge)) else {
                    continue;
                };
                let tip_pair = (out_tip, self.graph.conjugate_edge(in_tip));
                let (first, second) = tip_pair.min(conjugate_pair(self.graph, tip_pair));
                // The raw observations in the upstream buffer all have zero variance.
                self.buffer
                    .add(self.graph, first, second, Point::new(0, 1.0, 0.0));
            }
        }
    }

    fn prepare_tip_map(graph: &GapGraph, max_dist_to_tip: usize, threads: usize) -> TipMap {
        let _trace = scope("GapCloser::PrepareTipMap", "");
        prepare_edges(
            graph,
            threads,
            |out_tips, edge| {
                if !graph.is_dead_end(graph.edge_end(edge)) {
                    return;
                }
                record_tip(out_tips, edge, edge);
                let mut stack = vec![(edge, 0)];
                while let Some((edge_to_check, dist)) = stack.pop() {
                    let start = graph.edge_start(edge_to_check);
                    let dist = dist + graph.edge_length(edge_to_check);
                    if !graph.check_unique_outgoing_edge(start) || dist > max_dist_to_tip {
                        continue;
                    }
                    for incoming in graph.incoming_edges(start) {
                        record_tip(out_tips, incoming, edge);
                        stack.push((incoming, dist));
                    }
                }
            },
            |out_tips, local| {
                for (edge, tip) in local {
                    record_tip(out_tips, edge, tip);
                }
            },
        )
    }

    fn into_index(self) -> PairedInfoIndex {
        self.paired_index
            .into_inner()
            .expect("gap closer paired index lock poisoned")
    }
}

impl SequenceMapperListener for GapCloserPairedIndexFiller<'_> {
    fn start_process_library(&self, _: usize) {
        self.paired_index
            .lock()
            .expect("gap closer paired index lock poisoned")
            .clear();
    }

    fn stop_process_library(&self) {
        let buffer = self.buffer.take();
        self.paired_index
            .lock()
            .expect("gap closer paired index lock poisoned")
            .merge(self.graph, &buffer);
    }

    fn process_paired_read(
        &self,
        _: usize,
        _: &PairedRead,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_pair(first, second);
    }

    fn process_paired_read_seq(
        &self,
        _: usize,
        _: &PairedReadSeq,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_pair(first, second);
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.paired_index
            .lock()
            .expect("gap closer paired index lock poisoned")
            .bin_write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        self.paired_index
            .lock()
            .expect("gap closer paired index lock poisoned")
            .bin_read(self.graph, stream)
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let mut incoming = PairedInfoIndex::new();
        incoming.bin_read(self.graph, stream)?;
        self.paired_index
            .lock()
            .expect("gap closer paired index lock poisoned")
            .merge(self.graph, &incoming);
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct GapClosingStats {
    pub gaps_filled: usize,
    pub gaps_checked: usize,
}

pub struct GapCloser<'g> {
    graph: &'g mut Graph,
    k: usize,
    tips_paired_index: &'g mut PairedInfoIndex,
    min_intersection: usize,
    hamming_dist_bound: usize,
    weight_threshold: f32,
    avoid_rc_connections: bool,
}

impl<'g> GapCloser<'g> {
    pub fn new(
        graph: &'g mut Graph,
        tips_paired_index: &'g mut PairedInfoIndex,
        config: GapClosingConfig,
        hamming_dist_bound: usize,
    ) -> io::Result<Self> {
        let k = graph.k() as usize;
        if config.minimal_intersection >= k {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "minimum gap-closing intersection must be less than k",
            ));
        }
        Ok(Self {
            graph,
            k,
            tips_paired_index,
            min_intersection: config.minimal_intersection,
            hamming_dist_bound,
            weight_threshold: config.weight_threshold as f32,
            avoid_rc_connections: config.avoid_rc_connections,
        })
    }

    fn diff_pos(first: &Sequence, second: &Sequence) -> Vec<usize> {
        assert_eq!(first.size(), second.size());
        (0..first.size())
            .filter(|&i| first.get(i) != second.get(i))
            .collect()
    }

    fn limited_hamming_distance(first: &Sequence, second: &Sequence, bound: usize) -> usize {
        assert_eq!(first.size(), second.size());
        let mut distance = 0;
        for i in 0..first.size() {
            distance += usize::from(first.get(i) != second.get(i));
            if distance > bound {
                break;
            }
        }
        distance
    }

    fn pos_that_can_correct(
        &self,
        overlap_len: usize,
        mismatch_pos: &[usize],
        edge_len: usize,
        left_edge: bool,
    ) -> Vec<usize> {
        mismatch_pos
            .iter()
            .copied()
            .filter(|&position| {
                let relative = if left_edge {
                    position
                } else {
                    overlap_len - 1 - position
                };
                overlap_len - relative + self.k < edge_len
            })
            .collect()
    }

    fn can_correct_left(&self, edge: EdgeId, overlap: usize, mismatches: &[usize]) -> bool {
        self.pos_that_can_correct(
            overlap,
            mismatches,
            self.graph.edge_length(edge) + self.k,
            true,
        )
        .len()
            == mismatches.len()
    }

    fn can_correct_right(&self, edge: EdgeId, overlap: usize, mismatches: &[usize]) -> bool {
        self.pos_that_can_correct(
            overlap,
            mismatches,
            self.graph.edge_length(edge) + self.k,
            false,
        )
        .len()
            == mismatches.len()
    }

    fn matches_end(long: &Sequence, short: &Sequence, from_begin: bool) -> bool {
        let end = if from_begin {
            long.first(short.size())
        } else {
            long.last(short.size())
        };
        end == *short
    }

    fn correct_left(
        &mut self,
        first: EdgeId,
        second: EdgeId,
        overlap: usize,
        mismatches: &[usize],
    ) {
        let len = self.graph.edge_length(first);
        let split_pos = len + mismatches[0] - overlap;
        let new_sequence = &self
            .graph
            .edge_nucls(first)
            .subseq(split_pos, len + self.k - overlap)
            + &self.graph.edge_nucls(second).first(self.k);
        let (first, tail) = self.graph.split_edge(first, split_pos);
        self.tips_paired_index.remove_edge(self.graph, tail);
        let end = self.graph.edge_end(first);
        let start = self.graph.edge_start(second);
        assert!(Self::matches_end(
            &new_sequence,
            &self.graph.vertex_nucls(end),
            true
        ));
        assert!(Self::matches_end(
            &new_sequence,
            &self.graph.vertex_nucls(start),
            false
        ));
        self.graph.add_sequence_edge(end, start, &new_sequence);
    }

    fn correct_right(
        &mut self,
        first: EdgeId,
        second: EdgeId,
        overlap: usize,
        mismatches: &[usize],
    ) {
        let split_pos = mismatches[mismatches.len() - 1] + 1;
        let new_sequence = &self.graph.edge_nucls(first).last(self.k)
            + &self
                .graph
                .edge_nucls(second)
                .subseq(overlap, split_pos + self.k);
        let (head, second) = self.graph.split_edge(second, split_pos);
        self.tips_paired_index.remove_edge(self.graph, head);
        let end = self.graph.edge_end(first);
        let start = self.graph.edge_start(second);
        assert!(Self::matches_end(
            &new_sequence,
            &self.graph.vertex_nucls(end),
            true
        ));
        assert!(Self::matches_end(
            &new_sequence,
            &self.graph.vertex_nucls(start),
            false
        ));
        self.graph.add_sequence_edge(end, start, &new_sequence);
    }

    fn handle_positive_hamming_distance_case(
        &mut self,
        first: EdgeId,
        second: EdgeId,
        overlap: usize,
    ) -> bool {
        let positions = Self::diff_pos(
            &self.graph.edge_nucls(first).last(overlap),
            &self.graph.edge_nucls(second).first(overlap),
        );
        if self.can_correct_left(first, overlap, &positions) {
            self.correct_left(first, second, overlap, &positions);
            true
        } else if self.can_correct_right(second, overlap, &positions) {
            self.correct_right(first, second, overlap, &positions);
            true
        } else {
            false
        }
    }

    fn handle_simple_case(&mut self, first: EdgeId, second: EdgeId, overlap: usize) -> bool {
        assert!(overlap <= self.k);
        if overlap == self.k {
            return false;
        }
        let sequence = &self.graph.edge_nucls(first).last(self.k)
            + &self.graph.edge_nucls(second).subseq(overlap, self.k);
        self.graph.add_sequence_edge(
            self.graph.edge_end(first),
            self.graph.edge_start(second),
            &sequence,
        );
        true
    }

    fn process_pair(&mut self, first: EdgeId, second: EdgeId) -> bool {
        if self.avoid_rc_connections
            && (first == self.graph.conjugate_edge(second) || first == second)
        {
            return false;
        }
        let max_gap = self.k - self.min_intersection;
        for gap in 1..=max_gap {
            let overlap = self.k - gap;
            let suffix = self.graph.edge_nucls(first).last(overlap);
            let prefix = self.graph.edge_nucls(second).first(overlap);
            let distance =
                Self::limited_hamming_distance(&suffix, &prefix, self.hamming_dist_bound);
            if distance > self.hamming_dist_bound {
                continue;
            }
            let mut counts = [0; 4];
            for i in 0..overlap {
                counts[usize::from(suffix.get(i))] += 1;
            }
            let maximum = counts.into_iter().max().expect("nucleotide counts");
            let ratio = 0.8 + 0.2 * (gap - 1) as f64 / (max_gap - 1) as f64;
            if xmath::gr(maximum as f64, ratio * overlap as f64) {
                return false;
            }
            return if distance > 0 {
                self.handle_positive_hamming_distance_case(first, second, overlap)
            } else {
                self.handle_simple_case(first, second, overlap)
            };
        }
        false
    }

    fn collect_candidates(&self, threads: usize) -> BTreeMap<EdgeId, Vec<EdgeId>> {
        let _trace = scope("GapCloser::CollectCandidates", "");
        let graph: &GapGraph = &*self.graph;
        let index = &*self.tips_paired_index;
        let weight_threshold = self.weight_threshold;
        prepare_edges(
            graph,
            threads,
            move |candidates: &mut BTreeMap<_, _>, first| {
                if !graph.is_dead_end(graph.edge_end(first)) {
                    return;
                }
                let mut selected = Vec::new();
                for (second, points) in index.get_edge(graph, first) {
                    if first == second
                        || !graph.contains_edge(second)
                        || !graph.is_dead_start(graph.edge_start(second))
                    {
                        continue;
                    }
                    for point in points {
                        let weight = f32::from(point.weight);
                        if !xmath::ls(weight, weight_threshold) {
                            selected.push((second, weight));
                        }
                    }
                }
                if selected.is_empty() {
                    return;
                }
                selected.sort_by(|(first_edge, first_weight), (second_edge, second_weight)| {
                    if xmath::eq(*first_weight, *second_weight) {
                        first_edge.cmp(second_edge)
                    } else if xmath::gr(*first_weight, *second_weight) {
                        Ordering::Less
                    } else {
                        Ordering::Greater
                    }
                });
                candidates.insert(first, selected.into_iter().map(|(edge, _)| edge).collect());
            },
            |candidates, local| candidates.extend(local),
        )
    }

    pub fn close_short_gaps(&mut self) -> GapClosingStats {
        self.close_short_gaps_with_threads(1)
    }

    fn close_short_gaps_with_threads(&mut self, threads: usize) -> GapClosingStats {
        let candidates = self.collect_candidates(threads);
        let _trace = scope("GapCloser::CloseShortGaps", "");
        let mut stats = GapClosingStats::default();
        for (first, candidates) in candidates {
            for second in candidates {
                if !self.graph.contains_edge(first)
                    || !self.graph.contains_edge(second)
                    || !self.graph.is_dead_end(self.graph.edge_end(first))
                    || !self.graph.is_dead_start(self.graph.edge_start(second))
                {
                    continue;
                }
                stats.gaps_checked += 1;
                if self.process_pair(first, second) {
                    stats.gaps_filled += 1;
                    break;
                }
            }
        }
        compress_all_vertices(self.graph, 1, true);
        stats
    }
}

#[derive(Default)]
pub struct GapClosingBase {
    pub num_readers: usize,
}

impl GapClosingBase {
    pub fn execute<C: ConstructionContext>(
        &self,
        context: &mut C,
        config: GapClosingConfig,
        process_library: impl FnMut(
            &dyn SequenceMapperListener,
            &dyn SequenceMapper,
            &mut BinaryPairedStreams,
            usize,
        ) -> io::Result<()>,
    ) -> io::Result<()> {
        context.print_detail(InfoPrinterPos::BeforeFirstGapCloser)?;
        self.execute_with_mapper(context, config, &MapLibFunc, process_library)
    }

    pub(crate) fn execute_with_mapper<C: ConstructionContext>(
        &self,
        context: &mut C,
        config: GapClosingConfig,
        map_lib: &dyn MapLibBase,
        mut process_library: impl FnMut(
            &dyn SequenceMapperListener,
            &dyn SequenceMapper,
            &mut BinaryPairedStreams,
            usize,
        ) -> io::Result<()>,
    ) -> io::Result<()> {
        let launch = context.launch_info();
        let libraries: Vec<_> = launch
            .dataset
            .reads
            .libraries()
            .iter()
            .enumerate()
            .filter_map(|(i, library)| {
                (library.library_type() == LibraryType::PairedEnd).then_some(i)
            })
            .collect();
        if libraries.is_empty() {
            return Ok(());
        }
        let threads = launch.max_threads;
        let pack = context.graph_pack();
        let out_tips = GapCloserPairedIndexFiller::prepare_tip_map(
            &pack.graph,
            config.max_dist_to_tip,
            threads,
        );
        if out_tips.is_empty() {
            return Ok(());
        }
        let mut edges = Vec::with_capacity(out_tips.len() * 2);
        for &edge in out_tips.keys() {
            edges.push(edge);
            let conjugate = pack.graph.conjugate_edge(edge);
            if !out_tips.contains_key(&conjugate) {
                edges.push(conjugate);
            }
        }
        let index = EdgeIndex::with_threads(pack.workdir(), threads);
        {
            let _trace = scope("GapCloser::RefillTipIndex", "");
            prepare_mapping(map_lib, index.refill_edges(&pack.graph, &edges))?;
        }
        let mut handler = Some(index.attach(&mut context.graph_pack_mut().graph));

        let result = (|| {
            let mut initial_tips = Some(out_tips);
            for (position, &lib_index) in libraries.iter().enumerate() {
                let mut streams = prepare_mapping(
                    map_lib,
                    paired_binary_readers(
                        &context.launch_info().dataset.reads.libraries()[lib_index],
                        false,
                        0,
                        false,
                        self.num_readers,
                    ),
                )?;
                let mut paired_index = {
                    let pack = context.graph_pack();
                    let mapper = mapper_instance_with_index(pack, &index);
                    let tips = initial_tips.take().unwrap_or_else(|| {
                        GapCloserPairedIndexFiller::prepare_tip_map(
                            &pack.graph,
                            config.max_dist_to_tip,
                            threads,
                        )
                    });
                    let filler = GapCloserPairedIndexFiller::new(&pack.graph, tips);
                    let _trace = scope("GapCloser::MapLibrary", "");
                    process_library(&filler, &mapper, &mut streams, threads)?;
                    filler.into_index()
                };
                let graph = &mut context.graph_pack_mut().graph;
                if position + 1 == libraries.len() {
                    Self::remove_index_handler(graph, handler.take());
                    index.clear();
                }
                graph.core_mut().clear_state();
                GapCloser::new(graph, &mut paired_index, config, 0)?
                    .close_short_gaps_with_threads(threads);
            }
            Ok(())
        })();
        Self::remove_index_handler(&mut context.graph_pack_mut().graph, handler);
        result
    }

    fn remove_index_handler(graph: &mut Graph, id: Option<HandlerId>) {
        if let Some(id) = id {
            let _ = graph.remove_action_handler(id);
        }
    }
}

pub struct GapClosing {
    id: String,
    config: GapClosingConfig,
    base: GapClosingBase,
}

impl GapClosing {
    pub fn new(id: impl Into<String>, config: GapClosingConfig) -> Self {
        Self {
            id: id.into(),
            config,
            base: GapClosingBase::default(),
        }
    }

    fn process_library(
        listener: &dyn SequenceMapperListener,
        mapper: &dyn SequenceMapper,
        streams: &mut BinaryPairedStreams,
        nthreads: usize,
    ) -> io::Result<()> {
        let mut notifier = SequenceMapperNotifier::new(1);
        notifier.subscribe(listener, 0)?;
        notifier.process_library(streams, mapper, nthreads)
    }
}

impl<C: ConstructionContext> AssemblyStage<C> for GapClosing {
    fn name(&self) -> &str {
        "Gap Closer"
    }

    fn id(&self) -> &str {
        &self.id
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        self.base
            .execute(context, self.config, Self::process_library)
    }
}
