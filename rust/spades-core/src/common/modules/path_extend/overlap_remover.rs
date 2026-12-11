// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::common::assembly_graph::paths::{
    bidirectional_path::{BidirectionalPath, PathGraph},
    bidirectional_path_container::{BidirectionalPathSet, PathContainer},
};
use crate::common::sequence::range::Range;

use super::pe_utils::GraphCoverageMap;

pub type SplitsStorage = BTreeMap<u64, BTreeSet<usize>>;

pub struct OverlapFindingHelper<'a> {
    graph: &'a PathGraph,
    coverage: &'a GraphCoverageMap,
    min_edge_len: usize,
    max_diff: usize,
    try_extend: bool,
}

impl<'a> OverlapFindingHelper<'a> {
    pub fn new(
        graph: &'a PathGraph,
        coverage: &'a GraphCoverageMap,
        min_edge_len: usize,
        max_diff: usize,
    ) -> Self {
        Self {
            graph,
            coverage,
            min_edge_len,
            max_diff,
            try_extend: max_diff > 0,
        }
    }

    fn try_extend_to_end(&self, path: &BidirectionalPath, position: &mut usize) {
        if *position < path.size()
            && path
                .length_at(*position)
                .wrapping_add_signed(path.gap_distance(*position) as isize)
                <= self.max_diff
        {
            *position = path.size();
        }
    }

    fn try_extend_to_start(&self, path: &BidirectionalPath, position: &mut usize) {
        if *position > 0 && path.length().wrapping_sub(path.length_at(*position)) <= self.max_diff {
            *position = 0;
        }
    }

    fn compare_paths(
        &self,
        first: &BidirectionalPath,
        second: &BidirectionalPath,
        mut start2: usize,
    ) -> (Range, Range) {
        let mut shift1 = 0i32;
        let mut end1 = 0;
        let mut end2 = start2;
        let size2 = second.size();
        for i in 0..first.size() {
            if shift1.unsigned_abs() as usize > self.max_diff {
                break;
            }
            let edge = first.at(i);
            let mut matching_index = None;
            let mut shift2 = 0i32;
            for j in end2..size2 {
                if (end1 == 0 && j > start2) || shift2.unsigned_abs() as usize > self.max_diff {
                    break;
                }
                if edge == second.at(j)
                    && (end1 == 0
                        || shift1
                            .wrapping_add(first.gap_distance(i))
                            .wrapping_sub(shift2)
                            .wrapping_sub(second.gap_distance(j))
                            .unsigned_abs() as usize
                            <= self.max_diff)
                {
                    matching_index = Some(j);
                    break;
                }
                shift2 = shift2.wrapping_add(second.shift_length(self.graph, j));
            }
            if let Some(j) = matching_index {
                end1 = i + 1;
                end2 = j + 1;
                shift1 = 0;
            } else {
                shift1 = shift1.wrapping_add(first.shift_length(self.graph, i));
            }
        }
        if self.try_extend && end1 > 0 {
            self.try_extend_to_end(first, &mut end1);
            self.try_extend_to_end(second, &mut end2);
            self.try_extend_to_start(second, &mut start2);
        }
        (Range::new(0, end1), Range::new(start2, end2))
    }

    pub fn is_subpath(&self, path: &BidirectionalPath, other: &BidirectionalPath) -> bool {
        let size = path.size();
        (0..other.size()).any(|j| self.compare_paths(path, other, j).0.end_pos == size)
    }

    pub fn is_equal(&self, path: &BidirectionalPath, other: &BidirectionalPath) -> bool {
        self.common_prefix(path, other) == (path.size(), other.size())
    }

    pub fn common_prefix(
        &self,
        first: &BidirectionalPath,
        second: &BidirectionalPath,
    ) -> (usize, usize) {
        let mut answer = (0, 0);
        let mut cumulative = 0usize;
        let mut max_overlap = 0;
        for j in 0..second.size() {
            let (range1, range2) = self.compare_paths(first, second, j);
            if range2.start_pos == 0 && range1.size() > max_overlap {
                answer = (range1.end_pos, range2.end_pos);
                max_overlap = range1.size();
            }
            if !self.try_extend {
                break;
            }
            cumulative =
                cumulative.wrapping_add_signed(second.shift_length(self.graph, j) as isize);
            if cumulative > self.max_diff {
                break;
            }
        }
        answer
    }

    pub fn find_overlap(
        &self,
        first: &BidirectionalPath,
        second: &BidirectionalPath,
        end_start_only: bool,
    ) -> (Range, Range) {
        let mut max_overlap = 0;
        let mut matching = (Range::default(), Range::default());
        let size = second.size();
        for j in 0..size {
            let (range1, range2) = self.compare_paths(first, second, j);
            assert_eq!(range1.start_pos, 0);
            let ends_at_second_end = range2.end_pos == size;
            if end_start_only && !ends_at_second_end {
                continue;
            }
            let overlap = range1.size();
            if overlap > max_overlap || (overlap == max_overlap && ends_at_second_end) {
                max_overlap = overlap;
                matching = (range1, range2);
            }
        }
        matching
    }

    pub fn find_candidate_paths(&self, path: &BidirectionalPath) -> Vec<BidirectionalPath> {
        let mut selected = BidirectionalPathSet::new();
        let mut cumulative = 0usize;
        for (i, edge) in path.iter().enumerate() {
            if cumulative > self.max_diff {
                break;
            }
            if self.graph.edge_length(edge) >= self.min_edge_len {
                selected.extend(self.coverage.get_covering_paths(edge));
                cumulative =
                    cumulative.wrapping_add_signed(path.shift_length(self.graph, i) as isize);
            }
        }
        selected
            .into_iter()
            .filter_map(|path| path.upgrade())
            .collect()
    }
}

pub struct OverlapRemover<'a> {
    paths: &'a PathContainer,
    helper: OverlapFindingHelper<'a>,
    splits: SplitsStorage,
}

impl<'a> OverlapRemover<'a> {
    pub fn new(
        graph: &'a PathGraph,
        paths: &'a PathContainer,
        coverage: &'a GraphCoverageMap,
        min_edge_len: usize,
        max_diff: usize,
    ) -> Self {
        Self {
            paths,
            helper: OverlapFindingHelper::new(graph, coverage, min_edge_len, max_diff),
            splits: SplitsStorage::new(),
        }
    }

    fn already_added(&self, path: &BidirectionalPath, pos: usize) -> bool {
        self.splits
            .get(&path.get_id())
            .is_some_and(|splits| splits.contains(&pos))
    }

    fn already_added_range(&self, path: &BidirectionalPath, range: Range) -> bool {
        if range.start_pos == 0 && self.already_added(path, range.end_pos) {
            return true;
        }
        let size = path.size();
        if range.end_pos == size {
            let conjugate = path
                .get_conj_path()
                .expect("overlap path must have a conjugate");
            return self.already_added(&conjugate, size - range.start_pos);
        }
        false
    }

    fn analyze_overlaps(
        &self,
        path: &BidirectionalPath,
        other: &BidirectionalPath,
        end_start_only: bool,
        retain_one_copy: bool,
    ) -> usize {
        assert!(!retain_one_copy || !end_start_only);
        let (range, other_range) = self.helper.find_overlap(path, other, end_start_only);
        let mut overlap = range.size();
        if overlap == 0 {
            return 0;
        }
        let same_path = other.get_id() == path.get_id();
        let conjugate = path
            .get_conj_path()
            .expect("overlap path must have a conjugate");
        let conjugate_path = other.get_id() == conjugate.get_id();
        if retain_one_copy
            && self.already_added_range(other, other_range)
            && !conjugate_path
            && !same_path
        {
            return 0;
        }
        if same_path {
            if overlap == path.size() {
                return 0;
            }
            overlap = overlap.min(other_range.start_pos);
        }
        if conjugate_path {
            overlap = overlap.min(other.size() - other_range.end_pos);
        }
        overlap
    }

    fn mark_start_overlaps(
        &mut self,
        path: &BidirectionalPath,
        end_start_only: bool,
        retain_one_copy: bool,
    ) {
        let positions: BTreeSet<_> = self
            .helper
            .find_candidate_paths(path)
            .iter()
            .map(|candidate| {
                self.analyze_overlaps(path, candidate, end_start_only, retain_one_copy)
            })
            .filter(|&position| position > 0)
            .collect();
        if !positions.is_empty() {
            self.splits
                .entry(path.get_id())
                .or_default()
                .extend(positions);
        }
    }

    fn inner_mark_overlaps(&mut self, end_start_only: bool, retain_one_copy: bool) {
        let paths = self.paths;
        for (path, conjugate) in paths {
            if path.is_empty() {
                continue;
            }
            if path.is_cycle() {
                let overlap = path.get_cycle_overlapping();
                assert_eq!(overlap, conjugate.get_cycle_overlapping());
                if overlap > 0 {
                    self.splits
                        .entry(path.get_id())
                        .or_default()
                        .insert(overlap as usize);
                }
            } else {
                self.mark_start_overlaps(path, end_start_only, retain_one_copy);
                self.mark_start_overlaps(conjugate, end_start_only, retain_one_copy);
            }
        }
    }

    pub fn mark_overlaps(&mut self, end_start_only: bool, retain_one_copy: bool) {
        let _scope = crate::common::utils::perf::serial_time_trace::scope(
            "OverlapRemover::MarkOverlaps",
            "",
        );
        assert!(!end_start_only || !retain_one_copy);
        self.inner_mark_overlaps(true, false);
        if !end_start_only {
            self.inner_mark_overlaps(false, retain_one_copy);
        }
    }

    pub fn overlaps(&self) -> &SplitsStorage {
        &self.splits
    }

    pub fn into_overlaps(self) -> SplitsStorage {
        self.splits
    }
}

pub struct PathSplitter<'a> {
    graph: &'a PathGraph,
    splits: &'a SplitsStorage,
    paths: &'a mut PathContainer,
    coverage: &'a Arc<GraphCoverageMap>,
}

impl<'a> PathSplitter<'a> {
    pub fn new(
        graph: &'a PathGraph,
        splits: &'a SplitsStorage,
        paths: &'a mut PathContainer,
        coverage: &'a Arc<GraphCoverageMap>,
    ) -> Self {
        Self {
            graph,
            splits,
            paths,
            coverage,
        }
    }

    fn transform_conj_splits(&self, path: &BidirectionalPath) -> BTreeSet<usize> {
        let size = path.size();
        self.splits
            .get(&path.get_id())
            .into_iter()
            .flatten()
            .map(|pos| size - pos)
            .collect()
    }

    fn gather_all_splits(
        &self,
        path: &BidirectionalPath,
        conjugate: &BidirectionalPath,
    ) -> BTreeSet<usize> {
        assert_eq!(path.size(), conjugate.size());
        let mut positions = self.transform_conj_splits(conjugate);
        positions.extend(
            self.splits
                .get(&path.get_id())
                .into_iter()
                .flatten()
                .copied(),
        );
        positions
    }

    fn split_path(
        &mut self,
        path: &BidirectionalPath,
        conjugate: &BidirectionalPath,
        splits: BTreeSet<usize>,
    ) {
        let mut start = 0;
        let size = path.size();
        for split in splits
            .into_iter()
            .filter(|&split| split > 0 && split < size)
        {
            let piece = path.sub_path(self.graph, start, split);
            let pair = self.paths.create_pair(self.graph, piece);
            self.coverage.subscribe_pair(pair);
            start = split;
        }
        conjugate.pop_back_count(self.graph, start);
    }

    pub fn split(&mut self) {
        let _scope =
            crate::common::utils::perf::serial_time_trace::scope("PathSplitter::Split", "");
        for i in 0..self.paths.size() {
            let path = self
                .paths
                .get(i)
                .downgrade()
                .upgrade()
                .expect("container owns path");
            let conjugate = path.get_conj_path().expect("container owns conjugate path");
            let splits = self.gather_all_splits(&path, &conjugate);
            self.split_path(&path, &conjugate, splits);
        }
    }
}
