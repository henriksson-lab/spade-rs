// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap};
use std::hash::{Hash, Hasher};
use std::ops::{Deref, DerefMut};

use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::sequence::range::Range;
use crate::common::sequence::sequence_tools::{
    shw_distance, shw_distance_extended, string_distance,
};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct DijkstraReturnCode {
    pub queue_limit: bool,
    pub iter_limit: bool,
    pub not_connected: bool,
    pub no_path: bool,
    pub long_gap: bool,
    pub wide_gap: bool,
}

impl DijkstraReturnCode {
    pub fn status(self) -> u32 {
        u32::from(self.queue_limit)
            | (u32::from(self.iter_limit) << 1)
            | (u32::from(self.not_connected) << 2)
            | (u32::from(self.no_path) << 3)
            | (u32::from(self.long_gap) << 4)
            | (u32::from(self.wide_gap) << 5)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct DijkstraParams {
    pub queue_limit: usize,
    pub iteration_limit: usize,
    pub updates_limit: usize,
    pub find_shortest_path: bool,
    pub restore_mapping: bool,
    pub penalty_ratio: f32,
    pub max_ed_proportion: i32,
    pub ed_lower_bound: i32,
    pub ed_upper_bound: i32,
}

impl Default for DijkstraParams {
    fn default() -> Self {
        Self {
            queue_limit: 1_000_000,
            iteration_limit: 1_000_000,
            updates_limit: 1_000_000,
            find_shortest_path: true,
            restore_mapping: false,
            penalty_ratio: 200.0,
            max_ed_proportion: 3,
            ed_lower_bound: 200,
            ed_upper_bound: 1000,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GapClosingConfig {
    pub params: DijkstraParams,
    pub run_dijkstra: bool,
    pub max_gs_states: usize,
}

impl Default for GapClosingConfig {
    fn default() -> Self {
        Self {
            params: DijkstraParams::default(),
            run_dijkstra: false,
            max_gs_states: 120_000_000,
        }
    }
}

impl Deref for GapClosingConfig {
    type Target = DijkstraParams;

    fn deref(&self) -> &Self::Target {
        &self.params
    }
}

impl DerefMut for GapClosingConfig {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.params
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct EndsClosingConfig {
    pub params: DijkstraParams,
    pub max_restorable_length: i32,
}

impl Deref for EndsClosingConfig {
    type Target = DijkstraParams;

    fn deref(&self) -> &Self::Target {
        &self.params
    }
}

impl DerefMut for EndsClosingConfig {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.params
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, Ord, PartialEq, PartialOrd)]
pub struct GraphState {
    pub edge: EdgeId,
    pub start_pos: i32,
    pub end_pos: i32,
}

impl GraphState {
    pub fn new(edge: EdgeId, start_pos: i32, end_pos: i32) -> Self {
        Self {
            edge,
            start_pos,
            end_pos,
        }
    }

    pub fn str(&self) -> String {
        format!(
            "edge_id={} {}-{}",
            self.edge.int_id(),
            self.start_pos,
            self.end_pos
        )
    }
}

#[derive(Clone, Copy, Debug)]
pub struct QueueState {
    pub gs: GraphState,
    pub i: i32,
    pub is_empty: bool,
}

impl QueueState {
    pub fn new(edge: EdgeId, start_pos: i32, end_pos: i32, i: i32) -> Self {
        Self::from_graph_state(GraphState::new(edge, start_pos, end_pos), i)
    }

    pub fn from_graph_state(gs: GraphState, i: i32) -> Self {
        Self {
            gs,
            i,
            is_empty: false,
        }
    }

    pub fn empty(&self) -> bool {
        self.is_empty
    }

    pub fn str(&self) -> String {
        format!(
            "{} seq_ind={} empty={}",
            self.gs.str(),
            self.i,
            i32::from(self.is_empty)
        )
    }
}

impl Default for QueueState {
    fn default() -> Self {
        Self {
            gs: GraphState::default(),
            i: 0,
            is_empty: true,
        }
    }
}

impl PartialEq for QueueState {
    fn eq(&self, other: &Self) -> bool {
        self.gs == other.gs && self.i == other.i
    }
}

impl Eq for QueueState {}

impl PartialOrd for QueueState {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for QueueState {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.gs, self.i).cmp(&(other.gs, other.i))
    }
}

fn hash_size_t_pair(first: usize, mut second: usize) -> usize {
    second ^= second << 23;
    (second ^ first ^ (second >> 17) ^ (first >> 26)).wrapping_add(first)
}

impl Hash for QueueState {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_usize(hash_size_t_pair(
            hash_size_t_pair(self.gs.edge.int_id() as usize, self.gs.start_pos as usize),
            hash_size_t_pair(self.gs.end_pos as usize, self.i as usize),
        ));
    }
}

#[derive(Clone, Copy)]
enum SearchEnd<'a> {
    Gap {
        end_edge: EdgeId,
        end_pos: i32,
        reachable_vertices: &'a HashMap<VertexId, usize>,
    },
    ReadEnd,
}

pub struct DijkstraGraphSequenceBase<'a> {
    graph: &'a PositionGraph,
    config: DijkstraParams,
    sequence: &'a [u8],
    search_end: SearchEnd<'a>,
    end_state: QueueState,
    path_max_length: i32,
    min_score: i32,
    return_code: DijkstraReturnCode,
    queue: BTreeSet<(i32, QueueState)>,
    visited: HashMap<QueueState, i32>,
    prev_states: HashMap<QueueState, QueueState>,
    best_ed: Vec<i32>,
    updates: usize,
    mapping_path: MappingPath<EdgeId>,
}

impl<'a> DijkstraGraphSequenceBase<'a> {
    const SHORT_SEQ_LENGTH: i32 = 100;
    const ED_DEVIATION: i32 = 20;

    fn new(
        graph: &'a PositionGraph,
        config: DijkstraParams,
        sequence: &'a [u8],
        start_edge: EdgeId,
        start_pos: i32,
        path_max_length: i32,
        search_end: SearchEnd<'a>,
    ) -> Self {
        let mut base = Self {
            graph,
            config,
            sequence,
            search_end,
            end_state: QueueState::default(),
            path_max_length,
            min_score: i32::MAX,
            return_code: DijkstraReturnCode::default(),
            queue: BTreeSet::new(),
            visited: HashMap::new(),
            prev_states: HashMap::new(),
            best_ed: vec![path_max_length; sequence.len()],
            updates: 0,
            mapping_path: MappingPath::default(),
        };
        base.add_new_edge(
            GraphState::new(start_edge, start_pos, graph.edge_length(start_edge) as i32),
            QueueState::default(),
            0,
        );
        base
    }

    pub fn path(&self) -> Vec<EdgeId> {
        self.mapping_path.simple_path().to_vec()
    }

    pub fn mapping_path(&self) -> MappingPath<EdgeId> {
        self.mapping_path.clone()
    }

    pub fn path_str(&self) -> String {
        use std::fmt::Write as _;
        self.mapping_path
            .simple_path()
            .iter()
            .fold(String::new(), |mut path, edge| {
                write!(path, "{},", edge.int_id()).expect("write path to String");
                path
            })
    }

    pub fn edit_distance(&self) -> i32 {
        self.min_score
    }

    pub fn return_code(&self) -> DijkstraReturnCode {
        self.return_code
    }

    pub fn path_end_position(&self) -> i32 {
        self.end_state.gs.end_pos
    }

    pub fn seq_end_position(&self) -> i32 {
        self.end_state.i
    }

    fn is_better(&mut self, seq_index: i32, ed: i32) -> bool {
        if seq_index == self.sequence.len() as i32 {
            return ed <= self.path_max_length;
        }
        assert!(seq_index >= 0 && seq_index < self.sequence.len() as i32);
        let best = &mut self.best_ed[seq_index as usize];
        if seq_index < Self::SHORT_SEQ_LENGTH
            || best
                .wrapping_add((f64::from(seq_index) * f64::from(self.config.penalty_ratio)) as i32)
                .max(Self::ED_DEVIATION)
                >= ed
        {
            *best = (*best).min(ed);
            return true;
        }
        false
    }

    fn update(&mut self, state: QueueState, prev_state: QueueState, score: i32) {
        if let Some(&known) = self.visited.get(&state) {
            if known >= score {
                self.updates += 1;
                self.queue.remove(&(known, state));
                if self.is_better(state.i, score) {
                    self.queue.insert((score, state));
                    self.visited.insert(state, score);
                    self.prev_states.insert(state, prev_state);
                }
            }
        } else if self.is_better(state.i, score) {
            self.updates += 1;
            self.visited.insert(state, score);
            self.prev_states.insert(state, prev_state);
            self.queue.insert((score, state));
        }
    }

    fn add_new_edge(&mut self, state: GraphState, previous: QueueState, ed: i32) {
        let edge_sequence = self
            .graph
            .edge_data(state.edge)
            .nucls()
            .subseq(state.start_pos as usize, state.end_pos as usize)
            .str();
        if edge_sequence.is_empty() {
            self.update(
                QueueState::from_graph_state(state, previous.i),
                previous,
                ed,
            );
            return;
        }

        let score_limit = self.path_max_length - ed;
        if score_limit >= edge_sequence.len() as i32 {
            self.update(
                QueueState::from_graph_state(state, previous.i),
                previous,
                ed + edge_sequence.len() as i32,
            );
        }
        if previous.i < self.sequence.len() as i32 && score_limit >= 0 {
            let len = (self.graph.edge_length(state.edge) as i32 - state.start_pos
                + self.path_max_length)
                .min(self.sequence.len() as i32 - previous.i);
            let start = previous.i as usize;
            let subsequence = &self.sequence[start..start + len as usize];
            let mut positions = Vec::new();
            let mut scores = Vec::new();
            shw_distance_extended(
                subsequence,
                edge_sequence.as_bytes(),
                score_limit,
                &mut positions,
                &mut scores,
            );
            let mut previous_score = i32::MAX;
            for (i, (&position, &score)) in positions.iter().zip(&scores).enumerate() {
                if position >= 0 && score >= 0 {
                    let next_score = positions
                        .get(i + 1)
                        .zip(scores.get(i + 1))
                        .filter(|&(&position, &score)| position >= 0 && score >= 0)
                        .map_or(i32::MAX, |(_, &score)| score);
                    if score <= previous_score && score <= next_score {
                        self.update(
                            QueueState::from_graph_state(state, previous.i + position + 1),
                            previous,
                            ed + score,
                        );
                    }
                    previous_score = score;
                } else {
                    previous_score = i32::MAX;
                }
            }
        }
    }

    fn queue_limits_exceeded(&mut self, iteration: usize) -> bool {
        self.return_code.queue_limit = self.queue.len() > self.config.queue_limit;
        self.return_code.iter_limit = iteration > self.config.iteration_limit;
        self.return_code.status() != 0
    }

    fn run_dijkstra(&mut self) -> bool {
        let mut found_path = false;
        let mut iteration = 0;
        let mut ed = 0;
        let graph = self.graph;
        while !self.queue.is_empty()
            && !self.queue_limits_exceeded(iteration)
            && ed <= self.path_max_length
            && self.updates < self.config.updates_limit
        {
            let (_, state) = self.queue.pop_first().expect("nonempty search queue");
            ed = self.visited[&state];
            iteration += 1;
            if self.visited.contains_key(&self.end_state) {
                found_path = true;
            }
            if self.is_end_position(state) {
                self.end_state = state;
                return true;
            }
            for edge in graph.outgoing_edges(graph.edge_end(state.gs.edge)) {
                found_path = self.add_state(state, edge, ed);
                if !self.config.find_shortest_path && found_path {
                    return true;
                }
            }
            if !self.config.find_shortest_path && found_path {
                return true;
            }
        }
        found_path
    }

    pub fn close_gap(&mut self) {
        if !self.run_dijkstra() {
            self.return_code.no_path = true;
            return;
        }
        let mut state = self.end_state;
        while !state.empty() {
            self.min_score = self.visited[&self.end_state];
            let previous = self.prev_states[&state];
            self.mapping_path.push_back(
                state.gs.edge,
                MappingRange::new(
                    Range::new(previous.i as usize, state.i as usize),
                    Range::new(state.gs.start_pos as usize, state.gs.end_pos as usize),
                ),
            );
            state = previous;
        }
        self.mapping_path.reverse();
    }

    fn is_end_position(&self, state: QueueState) -> bool {
        if state.i != self.sequence.len() as i32 {
            return false;
        }
        match self.search_end {
            SearchEnd::Gap { .. } => {
                state.gs.edge == self.end_state.gs.edge
                    && state.gs.end_pos == self.end_state.gs.end_pos
            }
            SearchEnd::ReadEnd => true,
        }
    }

    fn add_state(&mut self, current: QueueState, edge: EdgeId, ed: i32) -> bool {
        match self.search_end {
            SearchEnd::Gap {
                end_edge,
                end_pos,
                reachable_vertices,
            } => self.add_gap_state(current, edge, ed, end_edge, end_pos, reachable_vertices),
            SearchEnd::ReadEnd => self.add_end_state(current, edge, ed),
        }
    }

    fn add_gap_state(
        &mut self,
        current: QueueState,
        edge: EdgeId,
        ed: i32,
        end_edge: EdgeId,
        end_pos: i32,
        reachable: &HashMap<VertexId, usize>,
    ) -> bool {
        let g = self.graph;
        if !reachable.is_empty() && !reachable.contains_key(&g.edge_end(current.gs.edge)) {
            return false;
        }
        if reachable.is_empty() || reachable.contains_key(&g.edge_end(edge)) {
            self.add_new_edge(
                GraphState::new(edge, 0, g.edge_length(edge) as i32),
                current,
                ed,
            );
        }
        if edge == end_edge && self.path_max_length - ed >= 0 {
            let sequence = &self.sequence[current.i as usize..];
            let edge_sequence = g.edge_data(edge).nucls().subseq(0, end_pos as usize).str();
            let score = string_distance(
                sequence,
                edge_sequence.as_bytes(),
                self.path_max_length - ed,
            );
            if score != i32::MAX {
                self.path_max_length = self.path_max_length.min(ed + score);
                let state = QueueState::new(edge, 0, end_pos, self.sequence.len() as i32);
                self.update(state, current, ed + score);
                return ed + score == self.path_max_length;
            }
        }
        false
    }

    fn add_end_state(&mut self, current: QueueState, edge: EdgeId, ed: i32) -> bool {
        if self.is_end_position(current) {
            return false;
        }

        let g = self.graph;
        self.add_new_edge(
            GraphState::new(edge, 0, g.edge_length(edge) as i32),
            current,
            ed,
        );
        assert!(self.sequence.len() >= current.i as usize);
        let remaining = self.sequence.len() - current.i as usize;
        let score_limit = self.path_max_length - ed;
        if score_limit >= 0
            && g.edge_length(edge) + g.master().k() as usize + score_limit as usize > remaining
        {
            let sequence = &self.sequence[current.i as usize..];
            let edge_sequence = g.edge_data(edge).nucls().str();
            let mut position = -1;
            let score = shw_distance(
                sequence,
                edge_sequence.as_bytes(),
                score_limit,
                &mut position,
            );
            if score != i32::MAX {
                self.path_max_length = self.path_max_length.min(ed + score);
                let state = QueueState::new(edge, 0, position + 1, self.sequence.len() as i32);
                self.update(state, current, ed + score);
                if ed + score == self.path_max_length {
                    self.end_state = state;
                    return true;
                }
            }
        }
        false
    }
}

pub struct DijkstraGapFiller<'a>(DijkstraGraphSequenceBase<'a>);

impl<'a> DijkstraGapFiller<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        config: &GapClosingConfig,
        sequence: &'a [u8],
        start_edge: EdgeId,
        end_edge: EdgeId,
        start_pos: i32,
        end_pos: i32,
        path_max_length: i32,
        reachable_vertices: &'a HashMap<VertexId, usize>,
    ) -> Self {
        let search_end = SearchEnd::Gap {
            end_edge,
            end_pos,
            reachable_vertices,
        };
        let mut base = DijkstraGraphSequenceBase::new(
            graph,
            config.params,
            sequence,
            start_edge,
            start_pos,
            path_max_length,
            search_end,
        );
        base.end_state = QueueState::new(end_edge, 0, end_pos, sequence.len() as i32);
        if start_edge == end_edge && end_pos > start_pos {
            let edge_sequence = graph
                .edge_data(start_edge)
                .nucls()
                .subseq(start_pos as usize, end_pos as usize)
                .str();
            let score = string_distance(sequence, edge_sequence.as_bytes(), path_max_length);
            if score != i32::MAX {
                base.path_max_length = base.path_max_length.min(score);
                let state = QueueState::new(start_edge, start_pos, end_pos, sequence.len() as i32);
                base.update(state, QueueState::default(), score);
                if score == base.path_max_length {
                    base.end_state = state;
                }
            }
        }
        Self(base)
    }
}

impl<'a> Deref for DijkstraGapFiller<'a> {
    type Target = DijkstraGraphSequenceBase<'a>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for DijkstraGapFiller<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

pub struct DijkstraEndsReconstructor<'a>(DijkstraGraphSequenceBase<'a>);

impl<'a> DijkstraEndsReconstructor<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        config: &EndsClosingConfig,
        sequence: &'a [u8],
        start_edge: EdgeId,
        start_pos: i32,
        path_max_length: i32,
    ) -> Self {
        let mut base = DijkstraGraphSequenceBase::new(
            graph,
            config.params,
            sequence,
            start_edge,
            start_pos,
            path_max_length,
            SearchEnd::ReadEnd,
        );
        let extension =
            graph.edge_length(start_edge) + graph.master().k() as usize - start_pos as usize;
        if extension.wrapping_add_signed(path_max_length as isize) > sequence.len() {
            let edge_sequence = graph
                .edge_data(start_edge)
                .nucls()
                .subseq_from(start_pos as usize)
                .str();
            let mut position = -1;
            let score = shw_distance(
                sequence,
                edge_sequence.as_bytes(),
                path_max_length,
                &mut position,
            );
            if score != i32::MAX {
                base.path_max_length = score;
                let state = QueueState::new(
                    start_edge,
                    start_pos,
                    start_pos + position + 1,
                    sequence.len() as i32,
                );
                base.update(state, QueueState::default(), score);
                base.end_state = state;
            }
        }
        Self(base)
    }
}

impl<'a> Deref for DijkstraEndsReconstructor<'a> {
    type Target = DijkstraGraphSequenceBase<'a>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for DijkstraEndsReconstructor<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
