// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{HashMap, HashSet, hash_map::Entry},
    hash::BuildHasherDefault,
};

use xxhash_rust::xxh3::Xxh3Default;

use super::{
    cursor::Cursor,
    cursor_utils::{extract_leftmost_cursors, vertex_cursors},
    depth_filter::DepthInt,
    fees::{DD, DM, DigitalCoding, Fees, II, IM, MD, MI, MM},
    pathtree::{EventType, PathCursor, PathLinkRef, PathSet},
};

type StateStorage<C, V> = HashMap<C, V, BuildHasherDefault<Xxh3Default>>;

#[derive(Clone)]
struct ScoredPathLink<C> {
    link: PathLinkRef<C>,
    score: f64,
}

#[derive(Clone, Copy)]
struct State<'a, C> {
    cursor: C,
    link: &'a PathLinkRef<C>,
    score: f64,
}

fn score_filter<C: Cursor, V>(
    states: &mut StateStorage<C, V>,
    n: usize,
    mut score: f64,
    get_score: impl Fn(&V) -> f64,
) -> usize {
    let n = n.min(states.len());
    if n == 0 {
        states.clear();
        return 0;
    }
    let mut scores: Vec<_> = states.values().map(&get_score).collect();
    let nth_score = *scores.select_nth_unstable_by(n - 1, f64::total_cmp).1;
    if nth_score < score {
        score = nth_score;
    }
    let previous_size = states.len();
    states.retain(|_, state| !(get_score(state) > score));
    previous_size - states.len()
}

#[derive(Clone, Default)]
struct DeletionStateSet<C> {
    states: StateStorage<C, ScoredPathLink<C>>,
}

impl<C: Cursor> DeletionStateSet<C> {
    fn states(&self) -> impl Iterator<Item = State<'_, C>> {
        self.states.iter().map(|(&cursor, entry)| State {
            cursor,
            link: &entry.link,
            score: entry.score,
        })
    }

    fn update(&mut self, score: f64, link: &PathLinkRef<C>) -> bool {
        match self.states.entry(link.cursor()) {
            Entry::Vacant(entry) => {
                entry.insert(ScoredPathLink {
                    link: link.clone(),
                    score,
                });
                true
            }
            Entry::Occupied(mut entry) if entry.get().score > score => {
                entry.insert(ScoredPathLink {
                    link: link.clone(),
                    score,
                });
                true
            }
            Entry::Occupied(_) => false,
        }
    }

    fn merge(&mut self, states: &StateSet<C>, fee: f64) -> usize {
        let mut count = 0;
        for state in states.states() {
            count += usize::from(self.update(state.score + fee, state.link));
        }
        count
    }

    fn increment(&mut self, fee: f64) {
        for entry in self.states.values_mut() {
            entry.score += fee;
        }
    }

    fn score_filter(&mut self, n: usize, score: f64) -> usize {
        score_filter(&mut self.states, n, score, |entry| entry.score)
    }

    fn size(&self) -> usize {
        self.states.len()
    }
}

#[derive(Default)]
struct StateSet<C> {
    states: StateStorage<C, PathLinkRef<C>>,
}

impl<C: Cursor> StateSet<C> {
    fn states(&self) -> impl Iterator<Item = State<'_, C>> {
        self.states.iter().map(|(&cursor, link)| State {
            cursor,
            link,
            score: link.score(),
        })
    }

    fn indexed_states<'a>(&'a self, keys: &'a [C]) -> impl Iterator<Item = State<'a, C>> + 'a {
        keys.iter().map(|&cursor| {
            let link = &self.states[&cursor];
            State {
                cursor,
                link,
                score: link.score(),
            }
        })
    }

    fn collapse_all(&self) -> usize {
        self.states
            .values()
            .filter(|link| link.collapse_and_trim())
            .count()
    }

    fn collapse_all_to_one(&self) -> usize {
        self.states
            .values()
            .filter(|link| link.collapse_and_trim_to_one())
            .count()
    }

    fn trim_all(&self) -> usize {
        self.states.values().filter(|link| link.trim()).count()
    }

    fn set_event(&self, m: usize, event_type: EventType) {
        for (&cursor, link) in &self.states {
            if !cursor.is_empty() {
                link.set_emission(m, event_type);
            }
        }
    }

    fn get_cost(&self, cursor: C) -> f64 {
        self.states
            .get(&cursor)
            .map_or(f64::INFINITY, PathLinkRef::score)
    }

    fn update(
        &mut self,
        cursor: C,
        score: f64,
        link: &PathLinkRef<C>,
        insertion_len: usize,
    ) -> bool {
        self.states
            .entry(cursor)
            .or_insert_with(|| PathLinkRef::create(cursor))
            .update(score, link, insertion_len)
    }

    fn score_filter(&mut self, n: usize, score: f64) -> usize {
        score_filter(&mut self.states, n, score, PathLinkRef::score)
    }

    fn size(&self) -> usize {
        self.states.len()
    }
}

fn emission_fee(code: &DigitalCoding, letter: u8, emissions: &[f64]) -> f64 {
    emissions
        .get(code.encode(letter))
        .copied()
        .unwrap_or(f64::INFINITY)
}

fn transfer<'a, C: Cursor + 'a>(
    to: &mut StateSet<C>,
    from: impl IntoIterator<Item = State<'a, C>>,
    fee: f64,
    emissions: &[f64],
    code: &DigitalCoding,
    initial: &[C],
    context: &C::Context,
) {
    for state in from {
        let nexts = if state.cursor.is_empty() {
            initial.to_vec()
        } else {
            state.cursor.next(context)
        };
        for next in nexts {
            let cost = state.score + fee + emission_fee(code, next.letter(context), emissions);
            to.update(next, cost, state.link, 1);
        }
    }
}

fn transfer_frame_shift<C: Cursor>(
    to: &mut StateSet<C>,
    from: &StateSet<C>,
    fee: f64,
    context: &C::Context,
) {
    for state in from.states() {
        if state.cursor.is_empty() {
            continue;
        }
        for next in state.cursor.next_frame_shift(context) {
            to.update(next, state.score + fee, state.link, 1);
        }
    }
}

struct InsertionLoop<'a, C: Cursor> {
    context: &'a C::Context,
    fees: &'a Fees,
    depth: &'a mut DepthInt<C>,
    vertices: &'a HashSet<C>,
}

impl<C: Cursor> InsertionLoop<'_, C> {
    fn loop_transfer_ff(
        &mut self,
        insertions: &mut StateSet<C>,
        fee: f64,
        emissions: &[f64],
        keys: &HashSet<C>,
    ) -> HashSet<C> {
        let mut next_insertions = StateSet::default();
        let mut updated_vertices = Vec::new();
        let mut updated_nonvertices = Vec::new();
        let mut relaxed = HashSet::new();
        let mut stack = extract_leftmost_cursors(keys, self.vertices, self.context);
        while let Some(cursor) = stack.pop() {
            let link = insertions.states[&cursor].clone();
            relaxed.insert(cursor);
            let required = self.fees.minimal_match_length as f64 - link.max_prefix_size() as f64;

            for next in cursor.next(self.context) {
                let cost = link.score()
                    + fee
                    + emission_fee(&self.fees.code, next.letter(self.context), emissions);
                if !self.vertices.contains(&next) {
                    assert!(
                        next.prev(self.context).len() == 1 && next.next(self.context).len() == 1
                    );
                    let successful = cost <= self.fees.absolute_threshold
                        && self.depth.depth_at_least(next, required, self.context)
                        && cost < insertions.get_cost(next);
                    if successful {
                        let new_link = PathLinkRef::create(next);
                        new_link.update(cost, &link, 1);
                        insertions.states.insert(next, new_link);
                        updated_nonvertices.push(next);
                        stack.push(next);
                    } else {
                        let mut cursor = next;
                        while !self.vertices.contains(&cursor) && !keys.contains(&cursor) {
                            cursor = cursor.next(self.context)[0];
                        }
                        if keys.contains(&cursor) && !self.vertices.contains(&cursor) {
                            stack.push(cursor);
                        }
                    }
                } else {
                    if cost > self.fees.absolute_threshold
                        || !self.depth.depth_at_least(next, required, self.context)
                    {
                        continue;
                    }
                    next_insertions.update(next, cost, &link, 1);
                    if cost < insertions.get_cost(next) {
                        updated_vertices.push(next);
                    }
                }
            }
        }

        assert!(
            keys.is_subset(&relaxed),
            "an insertion cursor was never relaxed"
        );
        updated_vertices.sort_unstable();
        updated_vertices.dedup();
        for cursor in &updated_vertices {
            let link = next_insertions
                .states
                .remove(cursor)
                .expect("relaxed insertion");
            insertions.states.insert(*cursor, link);
        }
        updated_vertices
            .into_iter()
            .chain(updated_nonvertices)
            .collect()
    }

    fn loop_transfer_negative(
        &mut self,
        insertions: &mut StateSet<C>,
        fee: f64,
        emissions: &[f64],
        keys: &[C],
        all: bool,
    ) -> Vec<C> {
        let mut next_insertions = StateSet::default();
        let mut updated = Vec::new();

        let mut process = |state: State<'_, C>| {
            let required =
                self.fees.minimal_match_length as f64 - state.link.max_prefix_size() as f64;
            for next in state.cursor.next(self.context) {
                let cost = state.score
                    + fee
                    + emission_fee(&self.fees.code, next.letter(self.context), emissions);
                if cost > self.fees.absolute_threshold
                    || !self.depth.depth_at_least(next, required, self.context)
                {
                    continue;
                }
                next_insertions.update(next, cost, state.link, 1);
                if cost < insertions.get_cost(next) {
                    updated.push(next);
                }
            }
        };
        if all {
            insertions.states().for_each(&mut process);
        } else {
            insertions.indexed_states(keys).for_each(&mut process);
        }

        updated.sort_unstable();
        updated.dedup();
        for cursor in &updated {
            let link = next_insertions
                .states
                .remove(cursor)
                .expect("relaxed insertion");
            insertions.states.insert(*cursor, link);
        }
        updated
    }

    fn i_loop_processing_ff_simple(&mut self, insertions: &mut StateSet<C>, m: usize) {
        let fees = self.fees;
        let mut updated: HashSet<_> = insertions.states.keys().copied().collect();
        insertions.set_event(m, EventType::Insertion);
        for i in 0..self.fees.max_insertion_length {
            if updated.is_empty() {
                break;
            }
            updated = self.loop_transfer_ff(insertions, fees.t[m][II], &fees.ins[m], &updated);
            log_loop_progress(insertions, updated.len(), i, m);
            for cursor in &updated {
                insertions.states[cursor].set_emission(m, EventType::Insertion);
            }
        }
    }

    fn i_loop_processing_universal(&mut self, insertions: &mut StateSet<C>, m: usize) {
        let fees = self.fees;
        let mut updated = Vec::new();
        insertions.set_event(m, EventType::Insertion);
        for i in 0..self.fees.max_insertion_length {
            if i != 0 && updated.is_empty() {
                break;
            }
            updated = self.loop_transfer_negative(
                insertions,
                fees.t[m][II],
                &fees.ins[m],
                &updated,
                i == 0,
            );
            log_loop_progress(insertions, updated.len(), i, m);
            for cursor in &updated {
                insertions.states[cursor].set_emission(m, EventType::Insertion);
            }
        }
    }

    fn i_loop_processing_checked(&mut self, insertions: &mut StateSet<C>, m: usize) {
        if self.fees.is_i_loop_non_negative(m) && self.fees.use_experimental_i_loop_processing {
            self.i_loop_processing_ff_simple(insertions, m);
        } else {
            self.i_loop_processing_universal(insertions, m);
        }
    }
}

fn log_loop_progress<C: Cursor>(states: &StateSet<C>, updated: usize, i: usize, m: usize) {
    if m == 0 || m.is_power_of_two() {
        path_log!(
            "Updated: {updated} over {} on i = {i} m = {m}",
            states.size()
        );
    }
}

fn dm_new<C: Cursor>(
    deletions: &mut DeletionStateSet<C>,
    matches: &mut StateSet<C>,
    insertions: &StateSet<C>,
    frame_shifts: &StateSet<C>,
    m: usize,
    fees: &Fees,
    initial: &[C],
    context: &C::Context,
) {
    let mut previous_matches = deletions.clone();
    let transition = fees.t[m - 1];
    deletions.increment(transition[DD]);
    deletions.merge(matches, transition[MD]);

    previous_matches.increment(transition[DM]);
    previous_matches.merge(matches, transition[MM]);
    previous_matches.merge(insertions, transition[IM]);
    previous_matches.merge(frame_shifts, transition[MM]);

    matches.states.clear();
    transfer(
        matches,
        previous_matches.states(),
        0.0,
        &fees.mat[m],
        &fees.code,
        initial,
        context,
    );
}

fn update_sink<'a, C: Cursor + 'a>(
    sink: &PathLinkRef<C>,
    states: impl IntoIterator<Item = State<'a, C>>,
    fee: f64,
) {
    for state in states {
        sink.update(state.score + fee, state.link, 1);
    }
}

pub fn find_best_path<C: PathCursor>(
    fees: &Fees,
    cursors: &[C],
    context: &C::Context,
) -> PathSet<C> {
    path_log!("pHMM size: {}", fees.m);
    if !fees.check_i_loop(0) {
        path_log!("Positive-score insertion at the beginning");
    }
    if !fees.check_i_loop(fees.m) {
        path_log!("Positive-score insertion at the end");
    }
    for i in 0..=fees.m {
        if !fees.check_i_loop(i) {
            path_log!("Positive-score insertion at position {i}");
        }
    }
    if !fees.check_i_negative_loops() {
        path_log!("MODEL CONTAINS POSITIVE-SCORE I-LOOPS");
    }

    let vertices = vertex_cursors(cursors, context);
    path_log!("Vertex cursors: {}/{}", vertices.len(), cursors.len());
    let mut depth = DepthInt::new();
    let required = fees.minimal_match_length as f64;
    path_log!(
        "Original (before filtering) initial set size: {}",
        cursors.len()
    );
    path_log!("Depth required: {required}");
    let initial: Vec<_> = cursors
        .iter()
        .copied()
        .filter(|&cursor| depth.depth_at_least(cursor, required, context))
        .collect();
    path_log!("Initial set size: {}", initial.len());

    let mut insertions = StateSet::default();
    let mut matches = StateSet::default();
    let mut deletions = DeletionStateSet::default();
    let mut frame_shifts = StateSet::default();
    let source = PathLinkRef::create_source();
    let sink = PathLinkRef::create_sink();
    matches.states.insert(C::default(), source.clone());

    path_log!("The number of links (M): {}", fees.m);
    transfer(
        &mut insertions,
        matches.states(),
        fees.t[0][MI],
        &fees.ins[0],
        &fees.code,
        &initial,
        context,
    );
    InsertionLoop {
        context,
        fees,
        depth: &mut depth,
        vertices: &vertices,
    }
    .i_loop_processing_checked(&mut insertions, 0);
    insertions.set_event(0, EventType::Insertion);

    transfer_frame_shift(&mut frame_shifts, &matches, fees.frame_shift_cost, context);
    frame_shifts.collapse_all_to_one();
    frame_shifts.set_event(0, EventType::FrameShift);

    for m in 1..=fees.m {
        if fees.local && m > 1 {
            deletions.update(fees.cleavage_cost, &source);
        }
        dm_new(
            &mut deletions,
            &mut matches,
            &insertions,
            &frame_shifts,
            m,
            fees,
            &initial,
            context,
        );
        matches.trim_all();
        matches.collapse_all();

        insertions.states.clear();
        transfer(
            &mut insertions,
            matches.states(),
            fees.t[m][MI],
            &fees.ins[m],
            &fees.code,
            &initial,
            context,
        );
        InsertionLoop {
            context,
            fees,
            depth: &mut depth,
            vertices: &vertices,
        }
        .i_loop_processing_checked(&mut insertions, m);

        frame_shifts.states.clear();
        transfer_frame_shift(&mut frame_shifts, &matches, fees.frame_shift_cost, context);
        frame_shifts.collapse_all_to_one();

        insertions.set_event(m, EventType::Insertion);
        matches.set_event(m, EventType::Match);
        frame_shifts.set_event(m, EventType::FrameShift);

        let n_of_states =
            deletions.size() + insertions.size() + matches.size() + frame_shifts.size();
        let top = if m > 500 {
            fees.state_limits.l500
        } else if m > 100 {
            fees.state_limits.l100
        } else if m > 25 {
            fees.state_limits.l25
        } else {
            n_of_states
        };
        if m.is_power_of_two() {
            path_log!("Step #: {m}");
            path_log!(
                "# states {m} => {n_of_states}: I = {} M = {} D = {} F = {}",
                insertions.size(),
                matches.size(),
                deletions.size(),
                frame_shifts.size(),
            );
        }

        insertions.score_filter(top, fees.absolute_threshold);
        matches.score_filter(top, fees.absolute_threshold);
        deletions.score_filter(top, fees.absolute_threshold);
        frame_shifts.score_filter(top, fees.absolute_threshold);

        let mut depth_filtered = 0;
        for states in [&mut insertions, &mut matches] {
            let previous = states.size();
            states.states.retain(|&cursor, link| {
                let required =
                    fees.minimal_match_length as f64 - link.max_prefix_size() as f64 + 1.0;
                depth.depth_at_least(cursor, required, context)
            });
            depth_filtered += previous - states.size();
        }

        if fees.local {
            update_sink(&sink, deletions.states(), fees.cleavage_cost);
        }
        if m.is_power_of_two() {
            path_log!("depth-filtered {depth_filtered} position in HMM {m}");
            path_log!(
                "I = {} M = {} D = {}",
                insertions.size(),
                matches.size(),
                deletions.size()
            );
            let mut scores: Vec<_> = matches.states().map(|state| -state.score).collect();
            scores.sort_unstable_by(|left, right| right.total_cmp(left));
            scores.truncate(100);
            path_log!("Top scores: {scores:?}");
        }
    }

    path_log!("Max stack size in Depth: {}", depth.max_stack_size());
    update_sink(&sink, deletions.states(), fees.t[fees.m][DM]);
    update_sink(&sink, insertions.states(), fees.t[fees.m][IM]);
    update_sink(&sink, frame_shifts.states(), fees.t[fees.m][MM]);
    update_sink(&sink, matches.states(), fees.t[fees.m][MM]);
    sink.collapse_and_trim();

    path_log!("Sink size: {}", sink.size());
    PathSet::new(sink)
}
