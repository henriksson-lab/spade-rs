// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Index;
use std::slice;

use super::bidirectional_path::{BidirectionalPath, PathGraph, WeakBidirectionalPath};

pub struct PathComparator;

impl PathComparator {
    pub fn compare(first: &BidirectionalPath, second: &BidirectionalPath) -> Ordering {
        first.get_id().cmp(&second.get_id())
    }
}

/// Weak path identity for collections ordered by the path's ID.
#[derive(Clone)]
pub struct PathKey {
    id: u64,
    path: WeakBidirectionalPath,
}

impl PathKey {
    pub fn id(&self) -> u64 {
        self.id
    }

    pub fn upgrade(&self) -> Option<BidirectionalPath> {
        self.path.upgrade()
    }
}

impl From<&BidirectionalPath> for PathKey {
    fn from(path: &BidirectionalPath) -> Self {
        Self {
            id: path.get_id(),
            path: path.downgrade(),
        }
    }
}

impl PartialEq for PathKey {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

impl Eq for PathKey {}

impl PartialOrd for PathKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for PathKey {
    fn cmp(&self, other: &Self) -> Ordering {
        self.id.cmp(&other.id)
    }
}

pub type BidirectionalPathSet = BTreeSet<PathKey>;
pub type BidirectionalPathMap<T> = BTreeMap<PathKey, T>;
pub type BidirectionalPathMultiset = BidirectionalPathMap<usize>;
pub type PathPair = (BidirectionalPath, BidirectionalPath);
pub type PathContainerT = Vec<PathPair>;

#[derive(Default)]
pub struct PathContainer {
    data: PathContainerT,
}

impl PathContainer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_pairs<'a>(pairs: impl IntoIterator<Item = &'a PathPair>) -> Self {
        let mut result = Self::new();
        for (path, conjugate) in pairs {
            result.add_pair(path.clone(), conjugate.clone());
        }
        result
    }

    pub fn get(&self, index: usize) -> &BidirectionalPath {
        &self.data[index].0
    }

    pub fn get_conjugate(&self, index: usize) -> &BidirectionalPath {
        &self.data[index].1
    }

    pub fn swap(&mut self, index: usize) {
        let (path, conjugate) = &mut self.data[index];
        std::mem::swap(path, conjugate);
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    pub fn clear(&mut self) {
        self.data.clear();
    }

    pub fn reserve(&mut self, size: usize) {
        self.data.reserve(size.saturating_sub(self.size()));
    }

    pub fn link_pair<'a>(
        &self,
        pair: &'a PathPair,
    ) -> (&'a BidirectionalPath, &'a BidirectionalPath) {
        pair.0.link_pair(&pair.1);
        (&pair.0, &pair.1)
    }

    pub fn add_pair(
        &mut self,
        path: BidirectionalPath,
        conjugate: BidirectionalPath,
    ) -> (&BidirectionalPath, &BidirectionalPath) {
        self.data.push((path, conjugate));
        self.link_pair(self.data.last().expect("path pair was just inserted"))
    }

    pub fn add(
        &mut self,
        graph: &PathGraph,
        path: BidirectionalPath,
    ) -> (&BidirectionalPath, &BidirectionalPath) {
        let conjugate = match path.get_conj_path() {
            Some(conjugate) => conjugate.clone(),
            None => path.clone_conjugate(graph),
        };
        self.add_pair(path, conjugate)
    }

    pub fn create_pair(
        &mut self,
        graph: &PathGraph,
        path: BidirectionalPath,
    ) -> (&BidirectionalPath, &BidirectionalPath) {
        self.add(graph, path)
    }

    pub fn create(&mut self, graph: &PathGraph, path: BidirectionalPath) -> &BidirectionalPath {
        self.create_pair(graph, path).0
    }

    pub fn sort_by_length(&mut self, descending: bool) {
        let _scope =
            crate::common::utils::perf::serial_time_trace::scope("PathContainer::SortByLength", "");
        self.data.sort_by(|(first, _), (second, _)| {
            let first_length = first.length();
            let second_length = second.length();
            if first.is_empty() || second.is_empty() || first_length != second_length {
                if descending {
                    second_length.cmp(&first_length)
                } else {
                    first_length.cmp(&second_length)
                }
            } else {
                first.front().int_id().cmp(&second.front().int_id())
            }
        });
    }

    pub fn iter(&self) -> slice::Iter<'_, PathPair> {
        self.data.iter()
    }

    pub fn erase(&mut self, index: usize) -> PathPair {
        self.data.remove(index)
    }

    pub fn print(&self, graph: &PathGraph, enabled: bool, mut emit: impl FnMut(&str)) {
        for (path, conjugate) in self {
            path.print_debug(graph, enabled, &mut emit);
            conjugate.print_debug(graph, enabled, &mut emit);
        }
    }

    pub fn filter_paths(&mut self, mut pred: impl FnMut(&BidirectionalPath) -> bool) {
        let _scope =
            crate::common::utils::perf::serial_time_trace::scope("PathContainer::FilterPaths", "");
        self.data.retain(|(path, conjugate)| {
            if pred(path) {
                assert!(pred(conjugate));
                false
            } else {
                true
            }
        });
    }

    pub fn filter_empty_paths(&mut self) {
        self.filter_paths(BidirectionalPath::is_empty);
    }
}

impl Index<usize> for PathContainer {
    type Output = BidirectionalPath;

    fn index(&self, index: usize) -> &Self::Output {
        self.get(index)
    }
}

impl<'a> IntoIterator for &'a PathContainer {
    type Item = &'a PathPair;
    type IntoIter = slice::Iter<'a, PathPair>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
