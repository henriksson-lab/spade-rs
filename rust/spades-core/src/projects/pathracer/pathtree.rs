// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::{BinaryHeap, HashSet, VecDeque},
    hash::Hash,
    ops::Deref,
    rc::Rc,
};

use super::{
    aa_cursor::AAGraphCursor,
    cached_aa_cursor::CachedAACursor,
    cached_cursor::CachedCursor,
    cursor::Cursor,
    debruijn_graph_cursor::DebruijnGraphCursor,
    fees::Fees,
    object_counter::{ObjectCounter, ObjectCounts},
    pathtrie::make_root,
    restricted_cursor::OptimizedRestrictedGraphCursor,
    reversed_cursor::ReversedGraphCursor,
    string_cursor::StringCursor,
    trie::Trie,
};

pub trait PathCursor: Cursor {
    type Nucleotide: Copy + Eq + Hash;

    fn extend_nucl_path(self, context: &Self::Context, result: &mut Vec<Self::Nucleotide>);
}

macro_rules! identity_path_cursor {
    ($($cursor:ty),* $(,)?) => {$(
        impl PathCursor for $cursor {
            type Nucleotide = Self;

            fn extend_nucl_path(self, _: &Self::Context, result: &mut Vec<Self>) {
                result.push(self);
            }
        }
    )*};
}
identity_path_cursor!(DebruijnGraphCursor, StringCursor, CachedCursor);

impl<C: Cursor> PathCursor for ReversedGraphCursor<C> {
    type Nucleotide = Self;

    fn extend_nucl_path(self, _: &Self::Context, result: &mut Vec<Self>) {
        result.push(self);
    }
}

impl<'a, C: Cursor + 'a> PathCursor for OptimizedRestrictedGraphCursor<'a, C>
where
    C::Context: 'a,
{
    type Nucleotide = Self;

    fn extend_nucl_path(self, _: &Self::Context, result: &mut Vec<Self>) {
        result.push(self);
    }
}

impl<C: Cursor> PathCursor for AAGraphCursor<C> {
    type Nucleotide = C;

    fn extend_nucl_path(self, _: &Self::Context, result: &mut Vec<C>) {
        result.extend(
            self.nucl_cursors()
                .into_iter()
                .filter(|cursor| !cursor.is_empty()),
        );
    }
}

impl PathCursor for CachedAACursor {
    type Nucleotide = usize;

    fn extend_nucl_path(self, context: &Self::Context, result: &mut Vec<usize>) {
        result.extend(self.nucl_cursor_indices(context));
    }
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EventType {
    #[default]
    None,
    Match,
    Insertion,
    FrameShift,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[repr(transparent)]
pub struct Event(u32);

impl Event {
    const M_MASK: u32 = u32::MAX >> 2;

    pub fn new(m: usize, event_type: EventType) -> Self {
        Self((m as u32 & Self::M_MASK) | ((event_type as u32) << 30))
    }

    pub fn m(self) -> usize {
        (self.0 & Self::M_MASK) as usize
    }

    pub fn event_type(self) -> EventType {
        match self.0 >> 30 {
            0 => EventType::None,
            1 => EventType::Match,
            2 => EventType::Insertion,
            _ => EventType::FrameShift,
        }
    }
}

pub fn path2string<C: Cursor>(path: &[C], context: &C::Context) -> Vec<u8> {
    path.iter()
        .map(|&cursor| {
            debug_assert!(!cursor.is_empty());
            cursor.letter(context)
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct AnnotatedPath<C> {
    pub path: Vec<C>,
    pub score: f64,
    pub events: Vec<Event>,
}

impl<C: Cursor> AnnotatedPath<C> {
    pub fn empty(&self) -> bool {
        self.path.is_empty()
    }

    pub fn size(&self) -> usize {
        debug_assert_eq!(self.path.len(), self.events.len());
        self.path.len()
    }

    pub fn alignment(&self, fees: &Fees, context: &C::Context) -> Vec<u8> {
        debug_assert_eq!(self.path.len(), self.events.len());
        let mut sequence = Vec::new();
        let mut previous_position = 0;
        for (&cursor, event) in self.path.iter().zip(&self.events) {
            debug_assert!(!cursor.is_empty());
            sequence.extend((previous_position + 1..event.m()).map(|_| b'-'));
            previous_position = event.m();
            sequence.push(match event.event_type() {
                EventType::Insertion => b'I',
                EventType::FrameShift if cursor.letter(context) == b'=' => b'G',
                EventType::FrameShift => b'P',
                EventType::Match if fees.consensus[event.m() - 1] == cursor.letter(context) => b'M',
                EventType::Match => b'X',
                EventType::None => panic!("missing emission event"),
            });
        }
        sequence.extend((previous_position + 1..=fees.m).map(|_| b'-'));
        sequence
    }

    pub fn str(&self, context: &C::Context) -> Vec<u8> {
        path2string(&self.path, context)
    }
}

static PATH_LINK_COUNTS: ObjectCounts = ObjectCounts::new();

pub type ScoredLink<C> = (f64, PathLinkRef<C>);

struct PathLink<C> {
    scores: Vec<ScoredLink<C>>,
    score: f64,
    cursor: C,
    event: Event,
    max_prefix_size: usize,
    _counter: ObjectCounter<'static>,
}

#[derive(Clone)]
pub struct PathLinkRef<C>(Rc<RefCell<PathLink<C>>>);

impl<C: Cursor> PathLinkRef<C> {
    pub fn create(cursor: C) -> Self {
        Self(Rc::new(RefCell::new(PathLink {
            cursor,
            scores: Vec::with_capacity(8),
            score: f64::INFINITY,
            event: Event::default(),
            max_prefix_size: 0,
            _counter: ObjectCounter::new(&PATH_LINK_COUNTS),
        })))
    }

    pub fn create_sink() -> Self {
        Self::create(C::default())
    }

    pub fn create_source() -> Self {
        let source = Self::create(C::default());
        source.0.borrow_mut().score = 0.0;
        source
    }

    pub fn duplicate(&self) -> Self {
        let original = self.0.borrow();
        Self(Rc::new(RefCell::new(PathLink {
            cursor: original.cursor,
            scores: original.scores.clone(),
            score: original.score,
            event: original.event,
            max_prefix_size: original.max_prefix_size,
            _counter: original._counter.clone(),
        })))
    }

    pub fn score(&self) -> f64 {
        self.0.borrow().score
    }

    pub fn cursor(&self) -> C {
        self.0.borrow().cursor
    }

    pub fn size(&self) -> usize {
        self.0.borrow().scores.len()
    }

    pub fn empty(&self) -> bool {
        self.size() == 0
    }

    pub fn is_source(&self) -> bool {
        let node = self.0.borrow();
        node.scores.is_empty() && node.score == 0.0
    }

    pub fn emission(&self) -> Event {
        self.0.borrow().event
    }

    pub fn set_emission(&self, model_position: usize, event_type: EventType) {
        self.0.borrow_mut().event = Event::new(model_position, event_type);
    }

    pub fn max_prefix_size(&self) -> usize {
        self.0.borrow().max_prefix_size
    }

    pub fn object_counts() -> &'static ObjectCounts {
        &PATH_LINK_COUNTS
    }

    pub fn get_unique_ancestor(&self) -> Option<Self> {
        let node = self.0.borrow();
        (node.scores.len() == 1).then(|| node.scores[0].1.clone())
    }

    pub fn best_ancestor(&self) -> Option<ScoredLink<C>> {
        self.0
            .borrow()
            .scores
            .iter()
            .min_by(|left, right| score_cmp(left.0, right.0))
            .cloned()
    }

    pub fn update(&self, score: f64, ancestor: &Self, insertion_len: usize) -> bool {
        let prefix_size = ancestor.max_prefix_size() + insertion_len;
        let mut node = self.0.borrow_mut();
        node.scores.push((score, ancestor.clone()));
        node.max_prefix_size = node.max_prefix_size.max(prefix_size);
        if node.score > score {
            node.score = score;
            true
        } else {
            false
        }
    }

    fn collapse_scores_left(scores: &mut Vec<ScoredLink<C>>) {
        scores.sort_unstable_by(|left, right| {
            left.1
                .cursor()
                .triplet_form()
                .cmp(&right.1.cursor().triplet_form())
                .then_with(|| score_cmp(left.0, right.0))
        });
        scores.dedup_by_key(|(_, link)| link.cursor().triplet_form());
    }

    fn trim_scores_left_to_one(scores: &mut Vec<ScoredLink<C>>) {
        scores.sort_unstable_by(|left, right| score_cmp(left.0, right.0));
        scores.truncate(1);
    }

    fn trim_scores_left(scores: &mut Vec<ScoredLink<C>>) {
        scores.sort_unstable_by(|left, right| score_cmp(left.0, right.0));
        if let Some(position) = scores.iter().position(|(_, link)| link.cursor().is_empty()) {
            scores.truncate(position.max(1));
        }
    }

    fn update_max_prefix_size(&self) {
        let maximum = self
            .0
            .borrow()
            .scores
            .iter()
            .map(|(_, link)| link.max_prefix_size() + 1)
            .max()
            .unwrap_or(0);
        self.0.borrow_mut().max_prefix_size = maximum;
    }

    pub fn trim(&self) -> bool {
        self.apply_trimming(Self::trim_scores_left)
    }

    pub fn collapse_and_trim(&self) -> bool {
        self.apply_trimming(|scores| {
            Self::collapse_scores_left(scores);
            Self::trim_scores_left(scores);
        })
    }

    pub fn collapse_and_trim_to_one(&self) -> bool {
        self.apply_trimming(|scores| {
            Self::collapse_scores_left(scores);
            Self::trim_scores_left_to_one(scores);
        })
    }

    fn apply_trimming(&self, trim: impl FnOnce(&mut Vec<ScoredLink<C>>)) -> bool {
        let previous = self.size();
        if previous <= 1 {
            return false;
        }
        let mut scores = std::mem::take(&mut self.0.borrow_mut().scores);
        trim(&mut scores);
        scores.shrink_to_fit();
        self.0.borrow_mut().scores = scores;
        self.update_max_prefix_size();
        self.size() != previous
    }

    pub fn is_collapsed(&self) -> bool {
        let mut scores = self.0.borrow().scores.clone();
        let original_size = scores.len();
        Self::collapse_scores_left(&mut scores);
        scores.len() == original_size
    }

    pub fn set_finishes(&self, finishes: &HashSet<C>) {
        let mut scores = std::mem::take(&mut self.0.borrow_mut().scores);
        scores.retain(|(_, link)| finishes.contains(&link.cursor()));
        self.0.borrow_mut().scores = scores;
        self.update_score();
    }

    fn update_score(&self) {
        let new_score = self
            .best_ancestor()
            .map_or(f64::INFINITY, |(score, _)| score);
        self.0.borrow_mut().score = new_score;
    }

    pub fn collect_const(&self) -> Vec<Self> {
        let mut checked = HashSet::new();
        let mut queue = VecDeque::from([self.clone()]);
        let mut result = Vec::new();
        while let Some(node) = queue.pop_front() {
            if !checked.insert(Rc::as_ptr(&node.0)) {
                continue;
            }
            queue.extend(node.0.borrow().scores.iter().map(|(_, link)| link.clone()));
            result.push(node);
        }
        result
    }

    pub fn collect_mutable(&self) -> Vec<Self> {
        self.collect_const()
    }

    pub fn collapse_all(&self) -> usize {
        let mut count = 0;
        for node in self.collect_mutable() {
            if node.collapse_and_trim() {
                count += 1;
                let event = node.emission();
                path_log!("Collapsed: {} {:?}", event.m(), event.event_type());
            }
        }
        count
    }

    pub fn has_sequence(&self, sequence: &[u8], context: &C::Context) -> usize {
        let mut nodes = self.collect_const();
        for &letter in sequence.iter().rev() {
            let mut matching = Vec::new();
            for node in nodes {
                for (_, next) in &node.0.borrow().scores {
                    let cursor = next.cursor();
                    if !cursor.is_empty() && cursor.letter(context) == letter {
                        matching.push(next.clone());
                    }
                }
            }
            nodes = matching;
        }
        nodes.len()
    }
}

fn score_cmp(a: f64, b: f64) -> Ordering {
    a.partial_cmp(&b).unwrap_or_else(|| a.total_cmp(&b))
}

struct QueueElement<C> {
    path: super::pathtrie::NodeRef<PathLinkRef<C>>,
    cost: f64,
}

impl<C> PartialEq for QueueElement<C> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl<C> Eq for QueueElement<C> {}

impl<C> Ord for QueueElement<C> {
    fn cmp(&self, other: &Self) -> Ordering {
        score_cmp(other.cost, self.cost)
    }
}

impl<C> PartialOrd for QueueElement<C> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<C: PathCursor> PathLinkRef<C> {
    pub fn top_k(&self, context: &C::Context, k: usize, min_score: f64) -> Vec<AnnotatedPath<C>> {
        let mut queue = BinaryHeap::from([QueueElement {
            path: make_root(self.clone()),
            cost: self.score(),
        }]);
        let mut result = Vec::new();
        let mut was_end_of_some_path = HashSet::new();
        let mut was_nonend_of_some_path = HashSet::new();
        let mut trie = Trie::default();

        while result.len() < k {
            let Some(entry) = queue.pop() else { break };
            if !entry.cost.is_finite() {
                break;
            }
            let link = entry.path.data();
            let id = Rc::as_ptr(&link.0);
            if let Some(previous) = entry.path.parent()
                && previous.data().cursor().is_empty()
            {
                was_end_of_some_path.insert(id);
                if was_nonend_of_some_path.contains(&id) {
                    continue;
                }
            } else if !entry.path.is_root() {
                if was_end_of_some_path.contains(&id) {
                    continue;
                }
                was_nonend_of_some_path.insert(id);
            }

            if link.is_source() {
                if -entry.cost < min_score {
                    break;
                }
                let mut annotated = AnnotatedPath {
                    path: Vec::new(),
                    score: -entry.cost,
                    events: Vec::new(),
                };
                for link in entry.path.collect() {
                    let cursor = link.cursor();
                    if !cursor.is_empty() {
                        annotated.path.push(cursor);
                        annotated.events.push(link.emission());
                    }
                }

                if annotated.empty() {
                    path_log!("Empty path reconstructed by top_k algorithm!");
                    break;
                }

                let mut nucleotide_path = Vec::new();
                for &cursor in &annotated.path {
                    cursor.extend_nucl_path(context, &mut nucleotide_path);
                }
                if trie.try_add(&nucleotide_path) {
                    result.push(annotated);
                }
                continue;
            }

            let node = link.0.borrow();
            for (score, ancestor) in &node.scores {
                queue.push(QueueElement {
                    path: entry.path.child(ancestor.clone()),
                    cost: entry.cost + (*score - node.score),
                });
            }
        }
        result
    }
}

pub struct PathContainer<C> {
    paths: Vec<AnnotatedPath<C>>,
}

impl<C: Cursor> PathContainer<C> {
    pub fn str(&self, index: usize, context: &C::Context) -> Vec<u8> {
        path2string(&self.paths[index].path, context)
    }

    pub fn alignment(&self, index: usize, fees: &Fees, context: &C::Context) -> Vec<u8> {
        self.paths[index].alignment(fees, context)
    }
}

impl<C> Deref for PathContainer<C> {
    type Target = [AnnotatedPath<C>];

    fn deref(&self) -> &Self::Target {
        &self.paths
    }
}

impl<C> IntoIterator for PathContainer<C> {
    type Item = AnnotatedPath<C>;
    type IntoIter = std::vec::IntoIter<Self::Item>;

    fn into_iter(self) -> Self::IntoIter {
        self.paths.into_iter()
    }
}

pub struct PathSet<C> {
    pathlink: PathLinkRef<C>,
}

impl<C: PathCursor> PathSet<C> {
    pub fn new(pathlink: PathLinkRef<C>) -> Self {
        Self { pathlink }
    }

    pub fn best_score(&self) -> f64 {
        -self.pathlink.score()
    }

    pub fn top_k(&self, context: &C::Context, k: usize, min_score: f64) -> PathContainer<C> {
        PathContainer {
            paths: self.pathlink.top_k(context, k, min_score),
        }
    }

    pub fn pathlink(&self) -> &PathLinkRef<C> {
        &self.pathlink
    }

    pub fn pathlink_mutable(&self) -> PathLinkRef<C> {
        self.pathlink.clone()
    }
}
