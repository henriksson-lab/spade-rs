// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::{c_char, c_int};
use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::ops::Index;
use std::path::Path;
use std::ptr;
use std::slice;
use std::sync::{Arc, Mutex, Weak};
use std::thread;

use crate::common::assembly_graph::graph_support::parallel_processing::ParallelChunks;

use super::gap_closing::{GapDescription, GapJoiner};
use crate::common::assembly_graph::core::action_handlers::{ActionHandler, GraphActionHandler};
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::core::observable_graph::HandlerId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::configs::aligner_config::PacbioProcessor;
use crate::common::io::binary::Serializer;
use crate::common::modules::simplification::compressor::compress_all_vertices;
use crate::common::sequence::sequence::Sequence;

pub type GapInfos = Vec<GapDescription>;
pub type EdgePair = (EdgeId, EdgeId);
type ConnectionSet = BTreeSet<EdgePair>;

pub fn conjugate(graph: &PositionGraph, pair: EdgePair) -> EdgePair {
    (graph.conjugate_edge(pair.1), graph.conjugate_edge(pair.0))
}

pub fn is_canonical(graph: &PositionGraph, pair: EdgePair) -> bool {
    pair <= conjugate(graph, pair)
}

pub fn is_canonical_edge(graph: &PositionGraph, edge: EdgeId) -> bool {
    edge <= graph.conjugate_edge(edge)
}

pub fn get_canonical(graph: &PositionGraph, pair: EdgePair) -> EdgePair {
    pair.min(conjugate(graph, pair))
}

#[derive(Clone, Default)]
pub struct GapStorage {
    inner_index: BTreeMap<EdgeId, GapInfos>,
    index: Vec<EdgeId>,
}

impl GapStorage {
    pub fn new() -> Self {
        Self::default()
    }

    fn hidden_add_gap(&mut self, gap: GapDescription) {
        self.inner_index.entry(gap.left()).or_default().push(gap);
    }

    fn fill_index(&mut self) -> usize {
        assert!(self.index.is_empty());
        self.index.extend(self.inner_index.keys().copied());
        self.index.len()
    }

    fn filter_by_candidates(&mut self, filter: impl Fn(&[GapDescription]) -> bool) {
        self.inner_index.retain(|_, gaps| {
            let retained: BTreeSet<_> = Self::edge_pair_gaps(gaps)
                .filter(|candidates| !filter(candidates))
                .map(|candidates| candidates[0].right())
                .collect();
            gaps.retain(|gap| retained.contains(&gap.right()));
            !gaps.is_empty()
        });
    }

    fn filter_by_edge_pair(&mut self, filter: impl Fn(EdgePair) -> bool) {
        self.filter_by_candidates(|gaps| filter((gaps[0].left(), gaps[0].right())));
    }

    fn filter_by_description(&mut self, filter: impl Fn(&GapDescription) -> bool) {
        self.inner_index.retain(|_, gaps| {
            gaps.retain(|gap| !filter(gap));
            !gaps.is_empty()
        });
    }

    fn second_edges(gaps: &[GapDescription]) -> impl Iterator<Item = EdgeId> + '_ {
        Self::edge_pair_gaps(gaps).map(|range| range[0].right())
    }

    fn get_all_connections(&self, graph: &PositionGraph) -> ConnectionSet {
        let mut connections = BTreeSet::new();
        for (&left, gaps) in &self.inner_index {
            for right in Self::second_edges(gaps) {
                let pair = (left, right);
                connections.insert(pair);
                connections.insert(conjugate(graph, pair));
            }
        }
        connections
    }

    fn detect_transitive(&self, graph: &PositionGraph) -> ConnectionSet {
        let connections = self.get_all_connections(graph);
        let mut redundant = BTreeSet::new();
        let pairs: Vec<_> = connections.iter().copied().collect();
        for options in pairs.chunk_by(|first, second| first.0 == second.0) {
            let left = options[0].0;
            for &(_, first) in options {
                for &(_, second) in options {
                    if first != second && connections.contains(&(first, second)) {
                        redundant.insert(get_canonical(graph, (left, second)));
                    }
                }
            }
        }
        redundant
    }

    fn ambiguously_extending(&self, graph: &PositionGraph) -> BTreeSet<EdgeId> {
        let mut ambiguous = BTreeSet::new();
        let mut left_edges = BTreeSet::new();
        for (&left, gaps) in &self.inner_index {
            for right in Self::second_edges(gaps) {
                for edge in [left, graph.conjugate_edge(right)] {
                    if !left_edges.insert(edge) {
                        ambiguous.insert(edge);
                    }
                }
            }
        }
        ambiguous
    }

    fn filter_index(&mut self, graph: &PositionGraph, min_weight: usize, max_flank: usize) {
        self.filter_by_description(|gap| {
            gap.left_trim() > max_flank || gap.right_trim() > max_flank
        });
        self.filter_by_candidates(|candidates| candidates.len() < min_weight);
        let transitive = self.detect_transitive(graph);
        self.filter_by_edge_pair(|pair| {
            assert!(is_canonical(graph, pair));
            transitive.contains(&pair)
        });
        let ambiguous = self.ambiguously_extending(graph);
        self.filter_by_edge_pair(|(left, right)| {
            ambiguous.contains(&left) || ambiguous.contains(&graph.conjugate_edge(right))
        });
    }

    pub fn inner_index(&self) -> &BTreeMap<EdgeId, GapInfos> {
        &self.inner_index
    }

    pub fn size(&self) -> usize {
        self.index.len()
    }

    pub fn add_gap(&mut self, graph: &PositionGraph, gap: GapDescription) {
        if is_canonical(graph, (gap.left(), gap.right())) {
            self.hidden_add_gap(gap);
        } else {
            self.hidden_add_gap(gap.conjugate(graph));
        }
    }

    pub fn add_storage(&mut self, other: &Self) {
        for (&edge, gaps) in &other.inner_index {
            self.inner_index
                .entry(edge)
                .or_default()
                .extend_from_slice(gaps);
        }
    }

    pub fn clear(&mut self) {
        *self = Self::default();
    }

    pub fn dump_to_file(&self, graph: &PositionGraph, path: &Path) -> io::Result<()> {
        let mut output = BufWriter::new(File::create(path)?);
        for (&edge, gaps) in &self.inner_index {
            let mut sorted: Vec<_> = gaps.iter().collect();
            sorted.sort_unstable();
            writeln!(output, "{} {}", edge.int_id(), sorted.len())?;
            for gap in sorted {
                write!(output, "{}", gap.str(graph))?;
            }
            writeln!(output)?;
        }
        output.flush()
    }

    pub fn edge_pair_gaps(gaps: &[GapDescription]) -> impl Iterator<Item = &[GapDescription]> {
        gaps.chunk_by(|first, second| first.right() == second.right())
    }

    pub fn prepare_gaps_for_closure(
        &mut self,
        graph: &PositionGraph,
        min_weight: usize,
        max_flank: usize,
    ) {
        for gaps in self.inner_index.values_mut() {
            gaps.sort_unstable();
        }
        self.filter_index(graph, min_weight, max_flank);
        self.fill_index();
    }
}

impl Index<usize> for GapStorage {
    type Output = EdgeId;

    fn index(&self, index: usize) -> &Self::Output {
        &self.index[index]
    }
}

impl Serializer for GapStorage {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.index.write(stream)?;
        self.inner_index.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            index: Vec::read(stream)?,
            inner_index: BTreeMap::read(stream)?,
        })
    }
}

unsafe extern "C" {
    fn spades_spoa_consensus(
        sequences: *const *const c_char,
        lengths: *const usize,
        count: usize,
        scores: *const i8,
        consensus: *mut *mut c_char,
        coverage: *mut *mut u32,
        length: *mut usize,
    ) -> c_int;
}

struct NativeConsensus {
    bases: *mut c_char,
    coverage: *mut u32,
    length: usize,
}

impl Drop for NativeConsensus {
    fn drop(&mut self) {
        // SAFETY: The bridge allocates each output with malloc or supplies a null pointer.
        unsafe {
            libc::free(self.bases.cast());
            libc::free(self.coverage.cast());
        }
    }
}

pub fn spoa_consensus(gap_sequences: &[String], config: &PacbioProcessor) -> io::Result<String> {
    let sequences: Vec<_> = gap_sequences
        .iter()
        .map(|sequence| sequence.as_ptr().cast())
        .collect();
    let lengths: Vec<_> = gap_sequences.iter().map(String::len).collect();
    let scores = [
        config.match_score,
        config.mismatch,
        config.gap_open,
        config.gap_extend,
        config.gap_open_second,
        config.gap_extend_second,
    ];
    let mut native = NativeConsensus {
        bases: ptr::null_mut(),
        coverage: ptr::null_mut(),
        length: 0,
    };
    // SAFETY: Pointer and length arrays match, their strings and settings remain live,
    // and the bridge initializes its three writable outputs before returning.
    let status = unsafe {
        spades_spoa_consensus(
            sequences.as_ptr(),
            lengths.as_ptr(),
            sequences.len(),
            scores.as_ptr(),
            &mut native.bases,
            &mut native.coverage,
            &mut native.length,
        )
    };
    if status != 0 {
        return Err(io::Error::other(format!(
            "SPOA consensus failed (status {status})"
        )));
    }
    if native.length == 0 {
        return Ok(String::new());
    }

    // SAFETY: A successful nonempty result owns exactly length bases and coverages.
    let bases = unsafe { slice::from_raw_parts(native.bases.cast::<u8>(), native.length) };
    // SAFETY: The coverage pointer is an aligned malloc allocation of length u32 values.
    let coverage = unsafe { slice::from_raw_parts(native.coverage, native.length) };
    let min_depth = gap_sequences.len() / 2;
    let Some(start) = coverage
        .iter()
        .position(|&depth| depth as usize >= min_depth)
    else {
        return Ok(String::new());
    };
    let end = coverage
        .iter()
        .rposition(|&depth| depth as usize >= min_depth)
        .expect("retained consensus");
    String::from_utf8(bases[start..=end].to_vec())
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))
}

pub fn trivial_consensus(gap_sequences: &[String], max_length: usize) -> String {
    let first = gap_sequences.first().expect("at least one gap sequence");
    if first.len() < max_length {
        first.clone()
    } else {
        String::new()
    }
}

type FateMap = BTreeMap<EdgeId, BTreeSet<EdgeId>>;

pub struct EdgeFateTracker {
    storage: Arc<Mutex<FateMap>>,
    handler: HandlerId,
}

impl EdgeFateTracker {
    pub fn new(graph: &mut Graph) -> Self {
        let storage = Arc::new(Mutex::new(BTreeMap::new()));
        let handler = graph.add_action_handler(GraphActionHandler::new(
            "EdgeFateTracker",
            FateHandler {
                storage: Arc::downgrade(&storage),
            },
        ));
        Self { storage, handler }
    }

    pub fn old_to_new_mapping(&self) -> BTreeMap<EdgeId, EdgeId> {
        let mut mapping = BTreeMap::new();
        let storage = self.storage.lock().expect("edge fate map is available");
        for (&new, old_edges) in &*storage {
            for &old in old_edges {
                assert!(mapping.insert(old, new).is_none());
            }
        }
        mapping
    }

    pub fn unregister(self, graph: &mut Graph) {
        graph.remove_action_handler(self.handler);
    }
}

struct FateHandler {
    storage: Weak<Mutex<FateMap>>,
}

impl FateHandler {
    fn fill_relevant(storage: &FateMap, edge: EdgeId, relevant: &mut BTreeSet<EdgeId>) {
        if let Some(old_edges) = storage.get(&edge) {
            relevant.extend(old_edges.iter().copied());
        } else {
            relevant.insert(edge);
        }
    }
}

impl ActionHandler<DeBruijnDataMaster> for FateHandler {
    fn is_alive(&self) -> bool {
        self.storage.strong_count() > 0
    }

    fn handle_add_edge(&mut self, _graph: &mut PositionGraph, edge: EdgeId) {
        if let Some(storage) = self.storage.upgrade() {
            storage
                .lock()
                .expect("edge fate map is available")
                .entry(edge)
                .or_default();
        }
    }

    fn handle_delete_edge(&mut self, _graph: &mut PositionGraph, edge: EdgeId) {
        if let Some(storage) = self.storage.upgrade() {
            storage
                .lock()
                .expect("edge fate map is available")
                .remove(&edge);
        }
    }

    fn handle_merge(&mut self, _graph: &mut PositionGraph, old: &[EdgeId], new: EdgeId) {
        if let Some(storage) = self.storage.upgrade() {
            let mut storage = storage.lock().expect("edge fate map is available");
            let mut relevant = BTreeSet::new();
            for &edge in old {
                Self::fill_relevant(&storage, edge, &mut relevant);
            }
            storage.insert(new, relevant);
        }
    }

    fn handle_glue(
        &mut self,
        _graph: &mut PositionGraph,
        _new: EdgeId,
        _first: EdgeId,
        _second: EdgeId,
    ) {
        assert!(!self.is_alive(), "gap joining cannot glue edges");
    }

    fn handle_split(
        &mut self,
        _graph: &mut PositionGraph,
        old: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        if let Some(storage) = self.storage.upgrade() {
            let mut storage = storage.lock().expect("edge fate map is available");
            let mut relevant = BTreeSet::new();
            Self::fill_relevant(&storage, old, &mut relevant);
            storage.insert(first, relevant.clone());
            storage.insert(second, relevant);
        }
    }
}

type SplitInfo = BTreeMap<EdgeId, (usize, usize)>;

pub struct MultiGapJoiner<'a> {
    graph: &'a mut Graph,
}

impl<'a> MultiGapJoiner<'a> {
    pub fn new(graph: &'a mut Graph) -> Self {
        Self { graph }
    }

    fn check_gaps_validity(graph: &PositionGraph, gaps: &[GapDescription]) -> bool {
        gaps.iter().all(|gap| {
            is_canonical(graph, (gap.left(), gap.right()))
                && gap.left() != gap.right()
                && gap.left() != graph.conjugate_edge(gap.right())
        })
    }

    fn add(
        graph: &PositionGraph,
        index: usize,
        mut edge: EdgeId,
        mut position: usize,
        primary: &mut SplitInfo,
        secondary: &mut SplitInfo,
    ) {
        let storage = if is_canonical_edge(graph, edge) {
            primary
        } else {
            edge = graph.conjugate_edge(edge);
            position = graph.edge_length(edge) - position;
            secondary
        };
        assert!(storage.insert(edge, (index, position)).is_none());
    }

    fn edges_needing_split(left: &SplitInfo, right: &SplitInfo) -> Vec<EdgeId> {
        left.keys()
            .filter(|edge| right.contains_key(edge))
            .copied()
            .collect()
    }

    fn artificial_split_pos(left: usize, right: usize) -> Option<usize> {
        if right < left + 2 {
            None
        } else {
            Some((left + right) / 2)
        }
    }

    fn update_left(
        graph: &PositionGraph,
        gap: &mut GapDescription,
        original: EdgePair,
        mut split: EdgePair,
    ) -> bool {
        let edge = gap.left();
        let original = if edge == original.1 {
            split = conjugate(graph, split);
            original.1
        } else {
            original.0
        };
        if edge == original {
            assert!(gap.left_trim() < graph.edge_length(split.1));
            gap.set_left(split.1);
            return true;
        }
        false
    }

    fn update_right(
        graph: &PositionGraph,
        gap: &mut GapDescription,
        original: EdgePair,
        mut split: EdgePair,
    ) -> bool {
        let edge = gap.right();
        let original = if edge == original.1 {
            split = conjugate(graph, split);
            original.1
        } else {
            original.0
        };
        if edge == original {
            assert!(gap.right_trim() < graph.edge_length(split.0));
            gap.set_right(split.0);
            return true;
        }
        false
    }

    fn update_gap(
        graph: &PositionGraph,
        gap: &mut GapDescription,
        original: EdgePair,
        split: EdgePair,
    ) {
        let left_changed = Self::update_left(graph, gap, original, split);
        let right_changed = Self::update_right(graph, gap, original, split);
        assert_ne!(left_changed, right_changed);
    }

    fn relevant_edges(graph: &PositionGraph, gap: &GapDescription) -> BTreeSet<EdgeId> {
        BTreeSet::from([
            gap.left(),
            graph.conjugate_edge(gap.left()),
            gap.right(),
            graph.conjugate_edge(gap.right()),
        ])
    }

    fn check_gaps(graph: &PositionGraph, gaps: &[GapDescription]) -> bool {
        let mut used_edges = BTreeSet::new();
        gaps.iter().all(|gap| {
            Self::relevant_edges(graph, gap)
                .into_iter()
                .all(|edge| used_edges.insert(edge))
        })
    }

    fn artificial_split_and_gap_update(&mut self, mut gaps: GapInfos) -> GapInfos {
        let graph = &mut *self.graph;
        let mut left = SplitInfo::new();
        let mut right = SplitInfo::new();
        for (index, gap) in gaps.iter().enumerate() {
            Self::add(
                graph,
                index,
                gap.left(),
                graph.edge_length(gap.left()) - gap.left_trim(),
                &mut right,
                &mut left,
            );
            Self::add(
                graph,
                index,
                gap.right(),
                gap.right_trim(),
                &mut left,
                &mut right,
            );
        }

        let mut ignored = BTreeSet::new();
        for edge in Self::edges_needing_split(&left, &right) {
            let (left_index, left_split) = left[&edge];
            let (right_index, right_split) = right[&edge];
            if let Some(position) = Self::artificial_split_pos(left_split, right_split) {
                let original = (edge, graph.conjugate_edge(edge));
                let split = graph.split_edge(edge, position);
                Self::update_gap(graph, &mut gaps[left_index], original, split);
                Self::update_gap(graph, &mut gaps[right_index], original, split);
            } else {
                ignored.extend([left_index, right_index]);
            }
        }

        let updated: Vec<_> = gaps
            .into_iter()
            .enumerate()
            .filter_map(|(index, gap)| (!ignored.contains(&index)).then_some(gap))
            .collect();
        assert!(Self::check_gaps(graph, &updated));
        updated
    }

    pub fn join(&mut self, gaps: GapInfos) -> usize {
        assert!(Self::check_gaps_validity(self.graph, &gaps));
        let gaps = self.artificial_split_and_gap_update(gaps);
        let mut joiner = GapJoiner::new(self.graph);
        for gap in &gaps {
            joiner.join(gap, false);
        }
        gaps.len()
    }
}

pub struct HybridGapCloser<'a, F> {
    storage: &'a GapStorage,
    min_weight: usize,
    consensus: F,
    pb_config: PacbioProcessor,
    max_consensus_reads: usize,
}

impl<'a, F> HybridGapCloser<'a, F>
where
    F: Fn(&[String], &PacbioProcessor) -> io::Result<String> + Sync,
{
    pub const DEFAULT_MAX_CONSENSUS_READS: usize = 20;

    pub fn new(
        storage: &'a GapStorage,
        min_weight: usize,
        consensus: F,
        pb_config: PacbioProcessor,
        max_consensus_reads: usize,
    ) -> Self {
        Self {
            storage,
            min_weight,
            consensus,
            pb_config,
            max_consensus_reads,
        }
    }

    fn construct_consensus_from_variants(
        &self,
        left: EdgeId,
        right: EdgeId,
        left_trim: usize,
        right_trim: usize,
        variants: &[String],
    ) -> io::Result<GapDescription> {
        let variants = &variants[..self.max_consensus_reads.min(variants.len())];
        let result = (self.consensus)(variants, &self.pb_config)?;
        Ok(GapDescription::with_filling(
            left,
            right,
            Sequence::from_sequence(result.as_bytes(), false),
            left_trim,
            right_trim,
        ))
    }

    fn pad_gaps(&self, graph: &PositionGraph, gaps: &[GapDescription]) -> GapInfos {
        let long_seq_limit = self.pb_config.long_seq_limit;
        let short_count = gaps
            .iter()
            .filter(|gap| gap.filling_seq().size() <= long_seq_limit)
            .count();
        let long_count = gaps.len() - short_count;
        let exclude_long = short_count >= self.min_weight && short_count > long_count;
        let kept = || {
            gaps.iter()
                .filter(|gap| !exclude_long || gap.filling_seq().size() <= long_seq_limit)
        };
        let (left_trim, right_trim) = kept().fold((0, 0), |(left, right), gap| {
            (left.max(gap.left_trim()), right.max(gap.right_trim()))
        });

        let k = graph.master().k() as usize;
        kept()
            .map(|gap| {
                let left_len = graph.edge_length(gap.left()) + k;
                let left = graph
                    .edge_data(gap.left())
                    .nucls()
                    .subseq(left_len - left_trim, left_len - gap.left_trim())
                    .str();
                let right = graph
                    .edge_data(gap.right())
                    .nucls()
                    .subseq(gap.right_trim(), right_trim)
                    .str();
                let mut bases = left;
                bases.push_str(&gap.filling_seq().str());
                bases.push_str(&right);
                GapDescription::with_filling(
                    gap.left(),
                    gap.right(),
                    Sequence::from_sequence(bases.as_bytes(), false),
                    left_trim,
                    right_trim,
                )
            })
            .collect()
    }

    fn construct_consensus_for_pair(
        &self,
        graph: &PositionGraph,
        candidates: &[GapDescription],
    ) -> io::Result<GapDescription> {
        assert!(candidates.len() >= self.min_weight);
        let padded = self.pad_gaps(graph, candidates);
        if padded.len() < self.min_weight {
            return Ok(GapDescription::default());
        }
        let variants: Vec<_> = padded.iter().map(|gap| gap.filling_seq().str()).collect();
        let representative = &padded[0];
        self.construct_consensus_from_variants(
            representative.left(),
            representative.right(),
            representative.left_trim(),
            representative.right_trim(),
            &variants,
        )
    }

    fn construct_consensus_for_edge(
        &self,
        graph: &PositionGraph,
        edge: EdgeId,
    ) -> io::Result<GapDescription> {
        let mut closures = Vec::new();
        for candidates in GapStorage::edge_pair_gaps(&self.storage.inner_index()[&edge]) {
            let consensus = self.construct_consensus_for_pair(graph, candidates)?;
            if consensus != GapDescription::default() {
                closures.push(consensus);
            }
        }
        if closures.len() == 1 {
            Ok(closures.pop().expect("unique gap closure"))
        } else {
            Ok(GapDescription::default())
        }
    }

    fn construct_consensus(
        &self,
        graph: &PositionGraph,
        thread_count: usize,
    ) -> io::Result<GapInfos> {
        let count = self.storage.size();
        if count == 0 {
            return Ok(Vec::new());
        }
        let process = |range: std::ops::Range<usize>| -> io::Result<GapInfos> {
            let mut closures = Vec::new();
            for index in range {
                let edge = self.storage[index];
                let closure = self.construct_consensus_for_edge(graph, edge)?;
                if closure != GapDescription::default() {
                    closures.push(closure);
                }
            }
            Ok(closures)
        };

        let workers = thread_count.max(1).min(count);
        if workers == 1 {
            return process(0..count);
        }
        thread::scope(|scope| {
            let chunk_size = count.div_ceil(workers);
            let jobs: Vec<_> = (0..count)
                .step_by(chunk_size)
                .map(|start| scope.spawn(move || process(start..(start + chunk_size).min(count))))
                .collect();
            let mut closures = Vec::new();
            for job in jobs {
                closures.extend(
                    job.join()
                        .map_err(|_| io::Error::other("gap consensus worker panicked"))??,
                );
            }
            Ok(closures)
        })
    }

    pub fn close(
        &self,
        graph: &mut Graph,
        thread_count: usize,
    ) -> io::Result<BTreeMap<EdgeId, EdgeId>> {
        let gaps = self.construct_consensus(graph, thread_count)?;
        let tracker = EdgeFateTracker::new(graph);
        MultiGapJoiner::new(graph).join(gaps);
        compress_all_vertices(graph, ParallelChunks::new(100, thread_count.max(1)), true);
        let replacements = tracker.old_to_new_mapping();
        tracker.unregister(graph);
        Ok(replacements)
    }
}
