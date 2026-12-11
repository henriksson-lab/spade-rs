// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{VecDeque, vec_deque};
use std::fmt;
use std::io::{self, Read, Write};
use std::ops::Index;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, RwLock, Weak};

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore, VertexId};
use crate::common::io::binary::{Serializer, bin_read, bin_write};
use crate::common::sequence::sequence_tools::reverse_complement;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Trash {
    pub previous: u32,
    pub current: u32,
}

pub type GapSeqType = Option<Vec<u8>>;

impl Serializer for Trash {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.previous)?;
        bin_write(stream, &self.current)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            previous: bin_read(stream)?,
            current: bin_read(stream)?,
        })
    }
}

#[derive(Clone, Debug)]
pub struct Gap {
    pub gap_seq: GapSeqType,
    pub gap: i32,
    pub trash: Trash,
    pub is_final: bool,
}

impl Gap {
    pub const INVALID_GAP: i32 = i32::MIN;
    pub const IS_FINAL_DEFAULT: bool = true;

    pub fn new(gap: i32) -> Self {
        Self::with_details(gap, Trash::default(), Self::IS_FINAL_DEFAULT, None)
    }

    pub fn with_details(gap: i32, trash: Trash, is_final: bool, gap_seq: Option<Vec<u8>>) -> Self {
        Self {
            gap_seq,
            gap,
            trash,
            is_final,
        }
    }

    pub fn with_sequence(gap_seq: Option<Vec<u8>>, gap: i32) -> Self {
        Self::with_details(gap, Trash::default(), Self::IS_FINAL_DEFAULT, gap_seq)
    }

    pub fn from_gap_sequence(gap_seq: Vec<u8>, gap: i32) -> Self {
        Self::with_sequence(Self::make_gap_seq(gap_seq), gap)
    }

    pub fn invalid() -> Self {
        Self::new(Self::INVALID_GAP)
    }

    pub fn conjugate(&self) -> Self {
        Self::with_details(
            self.gap,
            Trash {
                previous: self.trash.current,
                current: self.trash.previous,
            },
            self.is_final,
            self.gap_seq
                .as_deref()
                .and_then(|sequence| Self::make_gap_seq(reverse_complement(sequence))),
        )
    }

    pub fn overlap(&self, k: usize) -> i32 {
        (k as i32).wrapping_sub(self.gap)
    }

    pub fn overlap_after_trim(&self, k: usize) -> i32 {
        self.overlap(k)
            .wrapping_sub(self.trash.current as i32)
            .wrapping_sub(self.trash.previous as i32)
    }

    pub fn no_trash(&self) -> bool {
        self.trash == Trash::default()
    }

    pub fn copy_gap_seq(&self) -> Option<Vec<u8>> {
        self.gap_seq.clone()
    }

    pub fn make_gap_seq(gap_seq: Vec<u8>) -> Option<Vec<u8>> {
        (!gap_seq.is_empty()).then_some(gap_seq)
    }
}

impl Default for Gap {
    fn default() -> Self {
        Self::new(0)
    }
}

impl PartialEq for Gap {
    fn eq(&self, other: &Self) -> bool {
        self.gap == other.gap && self.trash == other.trash && self.is_final == other.is_final
    }
}

impl Eq for Gap {}

impl fmt::Display for Gap {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "[{}, {}, {}], final: {}",
            self.gap,
            self.trash.previous,
            self.trash.current,
            u8::from(self.is_final)
        )
    }
}

impl Serializer for Gap {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.gap_seq)?;
        bin_write(stream, &self.gap)?;
        bin_write(stream, &self.trash)?;
        bin_write(stream, &self.is_final)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            gap_seq: bin_read(stream)?,
            gap: bin_read(stream)?,
            trash: bin_read(stream)?,
            is_final: bin_read(stream)?,
        })
    }
}

#[derive(Clone, Debug, Default)]
pub struct SimpleBidirectionalPath {
    edges: VecDeque<EdgeId>,
    gaps: VecDeque<Gap>,
}

impl SimpleBidirectionalPath {
    pub fn new(path: Vec<EdgeId>) -> Self {
        let gaps = VecDeque::from(vec![Gap::default(); path.len()]);
        Self {
            edges: path.into(),
            gaps,
        }
    }

    pub fn size(&self) -> usize {
        self.edges.len()
    }

    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }

    pub fn at(&self, index: usize) -> EdgeId {
        self.edges[index]
    }

    pub fn gap_at(&self, index: usize) -> &Gap {
        &self.gaps[index]
    }

    pub fn set_gap_at(&mut self, index: usize, gap: Gap) {
        self.gaps[index] = gap;
    }

    pub fn back(&self) -> EdgeId {
        *self.edges.back().expect("path is empty")
    }

    pub fn front(&self) -> EdgeId {
        *self.edges.front().expect("path is empty")
    }

    pub fn push_back(&mut self, edge: EdgeId, gap: Gap) {
        assert!(!self.is_empty() || gap == Gap::default());
        self.edges.push_back(edge);
        self.gaps.push_back(gap);
    }

    pub fn push_back_path(&mut self, path: Self, gap: Gap) {
        if !path.is_empty() {
            self.gaps.push_back(gap);
            self.gaps.extend(path.gaps.into_iter().skip(1));
            self.edges.extend(path.edges);
        }
    }

    pub fn push_back_edges(&mut self, path: &[EdgeId], gap: Gap) {
        if !path.is_empty() {
            self.gaps.push_back(gap);
            self.gaps
                .resize(self.gaps.len() + path.len() - 1, Gap::default());
            self.edges.extend(path);
        }
    }

    pub fn pop_back(&mut self) {
        self.edges.pop_back();
        self.gaps.pop_back();
    }

    pub fn pop_back_count(&mut self, count: usize) {
        assert!(count <= self.size());
        self.edges.truncate(self.size() - count);
        self.gaps.truncate(self.size());
    }

    pub fn push_front(&mut self, edge: EdgeId, gap: Gap) {
        if let Some(first) = self.gaps.front_mut() {
            *first = gap;
        }
        self.edges.push_front(edge);
        self.gaps.push_front(Gap::default());
    }

    pub fn pop_front(&mut self) {
        self.edges.pop_front();
        self.gaps.pop_front();
        if let Some(first) = self.gaps.front_mut() {
            *first = Gap::default();
        }
    }

    pub fn clear(&mut self) {
        self.edges.clear();
        self.gaps.clear();
    }

    pub fn find_first(&self, edge: EdgeId) -> i32 {
        self.edges
            .iter()
            .position(|&item| item == edge)
            .map_or(-1, |index| index as i32)
    }

    pub fn find_last(&self, edge: EdgeId) -> i32 {
        self.edges
            .iter()
            .rposition(|&item| item == edge)
            .map_or(-1, |index| index as i32)
    }

    pub fn contains(&self, edge: EdgeId) -> bool {
        self.find_first(edge) != -1
    }

    pub fn find_all(&self, edge: EdgeId, start: usize) -> Vec<usize> {
        assert!(start < self.size());
        self.edges
            .iter()
            .enumerate()
            .skip(start)
            .filter_map(|(index, &item)| (item == edge).then_some(index))
            .collect()
    }

    pub fn compare_from(&self, from: usize, sample: &Self) -> bool {
        from <= self.size()
            && sample.size() <= self.size() - from
            && self
                .edges
                .iter()
                .skip(from)
                .take(sample.size())
                .eq(&sample.edges)
    }

    pub fn find_first_path(&self, path: &Self, from: usize) -> i32 {
        let Some(last) = self.size().checked_sub(path.size()) else {
            return -1;
        };
        (from..=last)
            .find(|&index| self.compare_from(index, path))
            .map_or(-1, |index| index as i32)
    }

    pub fn find_last_path(&self, path: &Self) -> i32 {
        let Some(last) = self.size().checked_sub(path.size()) else {
            return -1;
        };
        (0..=last)
            .rev()
            .find(|&index| self.compare_from(index, path))
            .map_or(-1, |index| index as i32)
    }

    pub fn sub_path(&self, from: usize, to: usize) -> Self {
        assert!(from <= to && to <= self.size());
        let mut result = Self::default();
        if from < to {
            result.push_back(self.edges[from], Gap::default());
            for i in from + 1..to {
                result.push_back(self.edges[i], self.gaps[i].clone());
            }
        }
        result
    }

    pub fn sub_path_from(&self, from: usize) -> Self {
        self.sub_path(from, self.size())
    }

    pub fn iter(&self) -> vec_deque::Iter<'_, EdgeId> {
        self.edges.iter()
    }
}

impl<'a> IntoIterator for &'a SimpleBidirectionalPath {
    type Item = &'a EdgeId;
    type IntoIter = vec_deque::Iter<'a, EdgeId>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl Index<usize> for SimpleBidirectionalPath {
    type Output = EdgeId;

    fn index(&self, index: usize) -> &Self::Output {
        &self.edges[index]
    }
}

impl PartialEq for SimpleBidirectionalPath {
    fn eq(&self, other: &Self) -> bool {
        self.edges == other.edges
    }
}

impl Eq for SimpleBidirectionalPath {}

impl Serializer for SimpleBidirectionalPath {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.edges.len())?;
        for edge in &self.edges {
            bin_write(stream, edge)?;
        }
        bin_write(stream, &self.gaps.len())?;
        for gap in &self.gaps {
            bin_write(stream, gap)?;
        }
        Ok(())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let count = bin_read::<usize, _>(stream)?;
        let mut edges = VecDeque::new();
        for _ in 0..count {
            edges.push_back(bin_read(stream)?);
        }
        let gaps_count = bin_read::<usize, _>(stream)?;
        if count != gaps_count {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "path edge and gap counts differ",
            ));
        }
        let mut gaps = VecDeque::new();
        for _ in 0..gaps_count {
            gaps.push_back(bin_read(stream)?);
        }
        Ok(Self { edges, gaps })
    }
}

pub type GappedPathStorage = Vec<SimpleBidirectionalPath>;
pub type TrustedPathsContainer = Vec<GappedPathStorage>;

pub type PathGraph = GraphCore<DeBruijnDataMaster>;

pub trait PathListener: Send + Sync {
    fn front_edge_added(
        &self,
        _graph: &PathGraph,
        _edge: EdgeId,
        _path: &BidirectionalPath,
        _gap: &Gap,
    ) {
    }
    fn back_edge_added(
        &self,
        _graph: &PathGraph,
        _edge: EdgeId,
        _path: &BidirectionalPath,
        _gap: &Gap,
    ) {
    }
    fn front_edge_removed(&self, _graph: &PathGraph, _edge: EdgeId, _path: &BidirectionalPath) {}
    fn back_edge_removed(&self, _graph: &PathGraph, _edge: EdgeId, _path: &BidirectionalPath) {}
}

#[derive(Clone, Copy)]
enum PathEvent<'a> {
    FrontAdded(EdgeId, &'a Gap),
    BackAdded(EdgeId, &'a Gap),
    FrontRemoved(EdgeId),
    BackRemoved(EdgeId),
}

impl PathEvent<'_> {
    fn dispatch(self, listener: &dyn PathListener, graph: &PathGraph, path: &BidirectionalPath) {
        match self {
            Self::FrontAdded(edge, gap) => listener.front_edge_added(graph, edge, path, gap),
            Self::BackAdded(edge, gap) => listener.back_edge_added(graph, edge, path, gap),
            Self::FrontRemoved(edge) => listener.front_edge_removed(graph, edge, path),
            Self::BackRemoved(edge) => listener.back_edge_removed(graph, edge, path),
        }
    }
}

#[derive(Clone)]
enum Listener {
    Path(WeakBidirectionalPath),
    External(Weak<dyn PathListener>),
}

#[derive(Clone)]
pub struct WeakBidirectionalPath(Weak<PathInner>);

impl WeakBidirectionalPath {
    pub fn upgrade(&self) -> Option<BidirectionalPath> {
        self.0.upgrade().map(|inner| BidirectionalPath { inner })
    }
}

struct PathState {
    path: SimpleBidirectionalPath,
    cumulative_len: VecDeque<usize>,
    conjugate: Option<WeakBidirectionalPath>,
    listeners: Vec<Listener>,
    weight: f32,
    cycle_overlapping: i32,
}

impl Default for PathState {
    fn default() -> Self {
        Self {
            path: SimpleBidirectionalPath::default(),
            cumulative_len: VecDeque::new(),
            conjugate: None,
            listeners: Vec::new(),
            weight: 1.0,
            cycle_overlapping: -1,
        }
    }
}

impl PathState {
    fn length(&self) -> usize {
        self.cumulative_len.front().map_or(0, |&length| {
            assert_eq!(self.path.gap_at(0).gap, 0);
            length
        })
    }

    fn increase_lengths(&mut self, length: usize, gap: i32) {
        for suffix in &mut self.cumulative_len {
            *suffix = suffix
                .wrapping_add(length)
                .wrapping_add_signed(gap as isize);
        }
        self.cumulative_len.push_back(length);
    }

    fn decrease_lengths(&mut self, length: usize, gap: i32) {
        for suffix in &mut self.cumulative_len {
            *suffix = suffix.wrapping_sub(length).wrapping_sub(gap as usize);
        }
        self.cumulative_len.pop_back();
    }

    fn decrease_cycle_overlapping(&mut self) {
        self.cycle_overlapping -= (self.cycle_overlapping >= 0) as i32;
    }
}

struct PathInner {
    id: u64,
    state: RwLock<PathState>,
}

static PATH_ID: AtomicU64 = AtomicU64::new(0);

/// Graph-aware path with a weakly linked conjugate and ordered mutation listeners.
/// Keep both members of a linked pair alive and serialize edits to the pair.
pub struct BidirectionalPath {
    inner: Arc<PathInner>,
}

impl BidirectionalPath {
    pub fn new() -> Self {
        Self::from_state(PathState::default())
    }

    fn from_state(state: PathState) -> Self {
        Self {
            inner: Arc::new(PathInner {
                id: PATH_ID.fetch_add(1, Ordering::Relaxed),
                state: RwLock::new(state),
            }),
        }
    }

    pub fn from_edge(graph: &PathGraph, edge: EdgeId) -> Self {
        let path = Self::new();
        path.push_back(graph, edge, Gap::default());
        path
    }

    pub fn from_edges(graph: &PathGraph, edges: Vec<EdgeId>) -> Self {
        Self::from_simple(graph, SimpleBidirectionalPath::new(edges))
    }

    pub fn from_simple(graph: &PathGraph, path: SimpleBidirectionalPath) -> Self {
        let mut state = PathState::default();
        state.path.push_back_path(path, Gap::default());
        let mut suffix = 0usize;
        for index in (0..state.path.size()).rev() {
            suffix = suffix.wrapping_add(graph.edge_length(state.path.at(index)));
            state.cumulative_len.push_front(suffix);
            suffix = suffix.wrapping_add_signed(state.path.gap_at(index).gap as isize);
        }
        Self::from_state(state)
    }

    fn read_state(&self) -> std::sync::RwLockReadGuard<'_, PathState> {
        self.inner.state.read().expect("path state poisoned")
    }

    fn write_state(&self) -> std::sync::RwLockWriteGuard<'_, PathState> {
        self.inner.state.write().expect("path state poisoned")
    }

    pub fn simple_path(&self) -> SimpleBidirectionalPath {
        self.read_state().path.clone()
    }

    pub fn size(&self) -> usize {
        self.read_state().path.size()
    }

    pub fn is_empty(&self) -> bool {
        self.read_state().path.is_empty()
    }

    pub fn at(&self, index: usize) -> EdgeId {
        self.read_state().path.at(index)
    }

    pub fn gap_at(&self, index: usize) -> Gap {
        self.read_state().path.gap_at(index).clone()
    }

    pub fn gap_distance(&self, index: usize) -> i32 {
        self.read_state().path.gap_at(index).gap
    }

    pub fn set_gap_at(&self, index: usize, gap: Gap) {
        let mut state = self.write_state();
        let old_gap = state.path.gap_at(index).gap;
        for suffix in state.cumulative_len.iter_mut().take(index) {
            *suffix = suffix
                .wrapping_sub(old_gap as usize)
                .wrapping_add_signed(gap.gap as isize);
        }
        state.path.set_gap_at(index, gap);
    }

    pub fn back(&self) -> EdgeId {
        self.read_state().path.back()
    }

    pub fn front(&self) -> EdgeId {
        self.read_state().path.front()
    }

    pub fn iter(&self) -> vec_deque::IntoIter<EdgeId> {
        self.read_state().path.edges.clone().into_iter()
    }

    pub fn find_first(&self, edge: EdgeId) -> i32 {
        self.read_state().path.find_first(edge)
    }

    pub fn find_last(&self, edge: EdgeId) -> i32 {
        self.read_state().path.find_last(edge)
    }

    pub fn contains(&self, edge: EdgeId) -> bool {
        self.read_state().path.contains(edge)
    }

    pub fn find_all(&self, edge: EdgeId, start: usize) -> Vec<usize> {
        self.read_state().path.find_all(edge, start)
    }

    pub fn compare_from(&self, from: usize, sample: &Self) -> bool {
        let sample = sample.simple_path();
        self.read_state().path.compare_from(from, &sample)
    }

    pub fn find_first_path(&self, sample: &Self, from: usize) -> i32 {
        let sample = sample.simple_path();
        self.read_state().path.find_first_path(&sample, from)
    }

    pub fn find_last_path(&self, sample: &Self) -> i32 {
        let sample = sample.simple_path();
        self.read_state().path.find_last_path(&sample)
    }

    pub fn conjugate(&self, graph: &PathGraph) -> Self {
        let result = Self::new();
        let state = self.read_state();
        if !state.path.is_empty() {
            result.push_back(
                graph,
                graph.conjugate_edge(state.path.back()),
                Gap::default(),
            );
            for i in (0..state.path.size() - 1).rev() {
                result.push_back(
                    graph,
                    graph.conjugate_edge(state.path.at(i)),
                    state.path.gap_at(i + 1).conjugate(),
                );
            }
            result.write_state().cycle_overlapping = state.cycle_overlapping;
        }
        result
    }

    pub fn clone_conjugate(&self, graph: &PathGraph) -> Self {
        self.conjugate(graph)
    }

    pub fn downgrade(&self) -> WeakBidirectionalPath {
        WeakBidirectionalPath(Arc::downgrade(&self.inner))
    }

    pub fn subscribe<L: PathListener + 'static>(&self, listener: &Arc<L>) {
        let listener: Arc<dyn PathListener> = Arc::clone(listener) as Arc<dyn PathListener>;
        self.subscribe_dyn(&listener);
    }

    pub fn subscribe_dyn(&self, listener: &Arc<dyn PathListener>) {
        self.write_state()
            .listeners
            .push(Listener::External(Arc::downgrade(listener)));
    }

    pub fn subscribe_path(&self, listener: &Self) {
        self.write_state()
            .listeners
            .push(Listener::Path(listener.downgrade()));
    }

    pub fn set_conj_path(&self, path: Option<&Self>) {
        self.write_state().conjugate = path.map(Self::downgrade);
    }

    pub fn get_conj_path(&self) -> Option<Self> {
        self.read_state().conjugate.as_ref()?.upgrade()
    }

    pub fn link_pair(&self, conjugate: &Self) {
        assert_ne!(self.get_id(), conjugate.get_id());
        self.set_conj_path(Some(conjugate));
        conjugate.set_conj_path(Some(self));
        self.subscribe_path(conjugate);
        conjugate.subscribe_path(self);
    }

    pub fn set_weight(&self, weight: f32) {
        self.write_state().weight = weight;
    }

    pub fn get_weight(&self) -> f64 {
        f64::from(self.read_state().weight)
    }

    pub fn set_cycle_overlapping(&self, new_overlapping: i32) -> bool {
        let conjugate = {
            let mut state = self.write_state();
            let size = state.path.size();
            if (size as i32) < new_overlapping {
                return false;
            }
            for i in 0..new_overlapping.max(0) as usize {
                let other = size - new_overlapping as usize + i;
                if state.path.at(i) != state.path.at(other)
                    || state.path.gap_at(i) != state.path.gap_at(other)
                {
                    return false;
                }
            }
            state.cycle_overlapping = new_overlapping;
            state.conjugate.clone()
        };
        if let Some(conjugate) = conjugate.and_then(|path| path.upgrade()) {
            conjugate.write_state().cycle_overlapping = new_overlapping;
        }
        true
    }

    pub fn get_cycle_overlapping(&self) -> i32 {
        self.read_state().cycle_overlapping
    }

    pub fn is_cycle(&self) -> bool {
        self.get_cycle_overlapping() >= 0
    }

    pub fn length(&self) -> usize {
        self.read_state().length()
    }

    pub fn shift_length(&self, graph: &PathGraph, index: usize) -> i32 {
        let state = self.read_state();
        state
            .path
            .gap_at(index)
            .gap
            .wrapping_add(graph.edge_length(state.path.at(index)) as i32)
    }

    pub fn length_at(&self, index: usize) -> usize {
        self.read_state().cumulative_len[index]
    }

    pub fn get_id(&self) -> u64 {
        self.inner.id
    }

    pub fn is_canonical(&self) -> bool {
        self.get_id()
            < self
                .get_conj_path()
                .expect("path has no conjugate")
                .get_id()
    }

    pub fn push_back(&self, graph: &PathGraph, edge: EdgeId, gap: Gap) {
        {
            let mut state = self.write_state();
            assert!(!state.path.is_empty() || gap == Gap::default());
            if state.cycle_overlapping >= 0 {
                assert_eq!(edge, state.path.at(state.cycle_overlapping as usize));
                state.cycle_overlapping += 1;
            }
            state.path.push_back(edge, gap.clone());
            state.increase_lengths(graph.edge_length(edge), gap.gap);
        }
        self.notify(graph, PathEvent::BackAdded(edge, &gap));
    }

    pub fn push_back_path(&self, graph: &PathGraph, path: &Self, gap: Gap) {
        let path = path.simple_path();
        if !path.is_empty() {
            assert_eq!(path.gap_at(0), &Gap::default());
            self.push_back(graph, path.at(0), gap);
            for i in 1..path.size() {
                self.push_back(graph, path.at(i), path.gap_at(i).clone());
            }
        }
    }

    pub fn push_back_edges(&self, graph: &PathGraph, edges: &[EdgeId], gap: Gap) {
        let (&first, rest) = edges.split_first().expect("path is empty");
        self.push_back(graph, first, gap);
        for &edge in rest {
            self.push_back(graph, edge, Gap::default());
        }
    }

    pub fn pop_back(&self, graph: &PathGraph) {
        let edge = {
            let mut state = self.write_state();
            if state.path.is_empty() {
                return;
            }
            let edge = state.path.back();
            let gap = state.path.gap_at(state.path.size() - 1).gap;
            state.decrease_lengths(graph.edge_length(edge), gap);
            state.path.pop_back();
            edge
        };
        self.notify(graph, PathEvent::BackRemoved(edge));
        self.write_state().decrease_cycle_overlapping();
    }

    pub fn pop_back_count(&self, graph: &PathGraph, count: usize) {
        for _ in 0..count {
            self.pop_back(graph);
        }
    }

    pub fn clear(&self, graph: &PathGraph) {
        while !self.is_empty() {
            self.pop_back(graph);
        }
    }

    fn push_front(&self, graph: &PathGraph, edge: EdgeId, gap: Gap) {
        {
            let mut state = self.write_state();
            if state.cycle_overlapping >= 0 {
                let index = state.path.size() - state.cycle_overlapping as usize - 1;
                assert_eq!(edge, state.path.at(index));
                state.cycle_overlapping += 1;
            }
            state.path.push_front(edge, gap.clone());
            let length = graph.edge_length(edge) as i32 as usize;
            let cumulative_len = state.cumulative_len.front().map_or(length, |suffix| {
                suffix
                    .wrapping_add(length)
                    .wrapping_add_signed(gap.gap as isize)
            });
            state.cumulative_len.push_front(cumulative_len);
        }
        self.notify(graph, PathEvent::FrontAdded(edge, &gap));
    }

    fn pop_front(&self, graph: &PathGraph) {
        let edge = {
            let mut state = self.write_state();
            let edge = state.path.front();
            state.cumulative_len.pop_front();
            state.path.pop_front();
            edge
        };
        self.notify(graph, PathEvent::FrontRemoved(edge));
        self.write_state().decrease_cycle_overlapping();
    }

    fn notify(&self, graph: &PathGraph, event: PathEvent<'_>) {
        // Callbacks can access this path and mutate its conjugate.
        let listeners = self.read_state().listeners.clone();
        for listener in listeners {
            match listener {
                Listener::Path(path) => {
                    if let Some(path) = path.upgrade() {
                        event.dispatch(&path, graph, self);
                    }
                }
                Listener::External(listener) => {
                    if let Some(listener) = listener.upgrade() {
                        event.dispatch(listener.as_ref(), graph, self);
                    }
                }
            }
        }
    }

    pub fn contains_vertex(&self, graph: &PathGraph, vertex: VertexId) -> bool {
        self.read_state()
            .path
            .iter()
            .any(|&edge| graph.edge_start(edge) == vertex || graph.edge_end(edge) == vertex)
    }

    pub fn sub_path(&self, graph: &PathGraph, from: usize, to: usize) -> Self {
        Self::from_simple(graph, self.read_state().path.sub_path(from, to))
    }

    pub fn sub_path_from(&self, graph: &PathGraph, from: usize) -> Self {
        Self::from_simple(graph, self.read_state().path.sub_path_from(from))
    }

    pub fn coverage(&self, graph: &PathGraph) -> f64 {
        let state = self.read_state();
        let cov = state
            .path
            .iter()
            .map(|&edge| CoverageIndex.coverage(graph, edge) * graph.edge_length(edge) as f64)
            .sum::<f64>();
        cov / state.length() as f64
    }

    pub fn is_circular(&self, graph: &PathGraph) -> bool {
        let state = self.read_state();
        !state.path.is_empty()
            && graph.edge_start(state.path.front()) == graph.edge_end(state.path.back())
    }

    pub fn print(&self, graph: &PathGraph, output: &mut impl fmt::Write) -> fmt::Result {
        let state = self.read_state();
        if state.path.is_empty() {
            return Ok(());
        }
        let length = state.length();
        writeln!(output, "Path {}", self.get_id())?;
        writeln!(output, "Length {length}")?;
        writeln!(output, "Weight {}", state.weight)?;
        writeln!(
            output,
            "#, edge (length), gap info, total length, total length from start"
        )?;
        for (i, &edge) in state.path.iter().enumerate() {
            let suffix = state.cumulative_len[i];
            writeln!(
                output,
                "{i}, {}, {}, {suffix}, {}",
                graph.edge_str(edge),
                state.path.gap_at(i),
                length.saturating_sub(suffix)
            )?;
        }
        Ok(())
    }

    pub fn str(&self, graph: &PathGraph) -> String {
        let mut output = String::new();
        self.print(graph, &mut output)
            .expect("printing to String cannot fail");
        output
    }

    pub fn print_lines(&self, graph: &PathGraph) -> Vec<String> {
        self.str(graph).trim().lines().map(str::to_owned).collect()
    }

    pub fn print_debug(&self, graph: &PathGraph, enabled: bool, emit: impl FnMut(&str)) {
        if enabled {
            self.print_info(graph, emit);
        }
    }

    pub fn print_info(&self, graph: &PathGraph, mut emit: impl FnMut(&str)) {
        for line in self.print_lines(graph) {
            emit(&line);
        }
    }
}

impl Default for BidirectionalPath {
    fn default() -> Self {
        Self::new()
    }
}

impl Clone for BidirectionalPath {
    fn clone(&self) -> Self {
        let state = self.read_state();
        Self::from_state(PathState {
            path: state.path.clone(),
            cumulative_len: state.cumulative_len.clone(),
            weight: state.weight,
            cycle_overlapping: state.cycle_overlapping,
            ..PathState::default()
        })
    }
}

impl PartialEq for BidirectionalPath {
    fn eq(&self, other: &Self) -> bool {
        self.simple_path() == other.simple_path()
    }
}

impl Eq for BidirectionalPath {}

impl PathListener for BidirectionalPath {
    fn back_edge_added(&self, graph: &PathGraph, edge: EdgeId, _path: &Self, gap: &Gap) {
        self.push_front(graph, graph.conjugate_edge(edge), gap.conjugate());
    }

    fn back_edge_removed(&self, graph: &PathGraph, _edge: EdgeId, _path: &Self) {
        self.pop_front(graph);
    }
}

pub fn skip_one_gap(
    graph: &PathGraph,
    end: EdgeId,
    path: &BidirectionalPath,
    gap: i32,
    mut pos: i32,
    forward: bool,
) -> i32 {
    let mut length = 0usize;
    while pos >= 0 && (pos as usize) < path.size() {
        let edge = path.at(pos as usize);
        if edge == end {
            return pos;
        }
        if length as i32 >= gap.wrapping_mul(2) {
            break;
        }
        length = length.wrapping_add(graph.edge_length(edge));
        pos += if forward { 1 } else { -1 };
    }
    -1
}

pub fn skip_gaps(
    graph: &PathGraph,
    first: (&BidirectionalPath, &mut usize, i32),
    second: (&BidirectionalPath, &mut usize, i32),
    use_gaps: bool,
    forward: bool,
) {
    let (path1, pos1, gap1) = first;
    let (path2, pos2, gap2) = second;
    if use_gaps && *pos1 < path1.size() && *pos2 < path2.size() {
        if gap1 > 0 && gap2 <= 0 {
            let next = skip_one_gap(graph, path1.at(*pos1), path2, gap1, *pos2 as i32, forward);
            if next >= 0 {
                *pos2 = next as usize;
            }
        } else if gap2 > 0 && gap1 <= 0 {
            let next = skip_one_gap(graph, path2.at(*pos2), path1, gap2, *pos1 as i32, forward);
            if next >= 0 {
                *pos1 = next as usize;
            }
        }
    }
}

pub fn first_not_equal_position(
    graph: &PathGraph,
    path1: &BidirectionalPath,
    pos1: usize,
    path2: &BidirectionalPath,
    pos2: usize,
    use_gaps: bool,
) -> usize {
    let mut pos1 = pos1;
    let mut pos2 = pos2;
    let mut gap1 = path1.read_state().path.gap_at(pos1).gap;
    let mut gap2 = path2.read_state().path.gap_at(pos2).gap;
    loop {
        if path1.at(pos1) != path2.at(pos2) {
            return pos1;
        }
        if pos1 == 0 || pos2 == 0 {
            return usize::MAX;
        }
        pos1 -= 1;
        pos2 -= 1;
        skip_gaps(
            graph,
            (path1, &mut pos1, gap1),
            (path2, &mut pos2, gap2),
            use_gaps,
            false,
        );
        gap1 = path1.read_state().path.gap_at(pos1).gap;
        gap2 = path2.read_state().path.gap_at(pos2).gap;
    }
}

pub fn equal_begins(
    graph: &PathGraph,
    path1: &BidirectionalPath,
    pos1: usize,
    path2: &BidirectionalPath,
    pos2: usize,
    use_gaps: bool,
) -> bool {
    first_not_equal_position(graph, path1, pos1, path2, pos2, use_gaps) == usize::MAX
}

pub fn last_not_equal_position(
    graph: &PathGraph,
    path1: &BidirectionalPath,
    pos1: usize,
    path2: &BidirectionalPath,
    pos2: usize,
    use_gaps: bool,
) -> usize {
    let mut pos1 = pos1;
    let mut pos2 = pos2;
    while pos1 < path1.size() && pos2 < path2.size() {
        if path1.at(pos1) != path2.at(pos2) {
            return pos1;
        }
        pos1 += 1;
        pos2 += 1;
        let gap1 = path1
            .read_state()
            .path
            .gaps
            .get(pos1)
            .map_or(0, |gap| gap.gap);
        let gap2 = path2
            .read_state()
            .path
            .gaps
            .get(pos2)
            .map_or(0, |gap| gap.gap);
        skip_gaps(
            graph,
            (path1, &mut pos1, gap1),
            (path2, &mut pos2, gap2),
            use_gaps,
            true,
        );
    }
    usize::MAX
}

pub fn equal_ends(
    graph: &PathGraph,
    path1: &BidirectionalPath,
    pos1: usize,
    path2: &BidirectionalPath,
    pos2: usize,
    use_gaps: bool,
) -> bool {
    last_not_equal_position(graph, path1, pos1, path2, pos2, use_gaps) == usize::MAX
}

pub fn ends_with_interstrand_bulge(graph: &PathGraph, path: &BidirectionalPath) -> bool {
    let state = path.read_state();
    if state.path.is_empty() {
        return false;
    }
    let edge = state.path.back();
    let start = graph.edge_start(edge);
    graph.edge_end(edge) == graph.conjugate_vertex(start)
        && edge != graph.conjugate_edge(edge)
        && graph.outgoing_edge_count(start) == 2
        && graph.check_unique_incoming_edge(start)
}
