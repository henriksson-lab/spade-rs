// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};

use crate::common::assembly_graph::{
    core::{
        basic_graph_stats::cumulative_length,
        graph::{EdgeId, VertexId},
    },
    paths::{
        bidirectional_path::{BidirectionalPath, Gap, PathGraph, Trash},
        bidirectional_path_container::PathContainer,
        path_processor::{PathStorageCallback, process_paths},
    },
};
use crate::common::utils::sort::libstdcxx_sort_by;

use super::super::{
    paired_library::PairedLibrary, scaff_supplementary::ScaffoldingUniqueEdgeStorage,
};

pub trait PathGapCloser {
    fn graph(&self) -> &PathGraph;

    fn close_gap(
        &self,
        original: &BidirectionalPath,
        position: usize,
        path: &BidirectionalPath,
    ) -> Gap;

    fn close_gaps(&self, path: &BidirectionalPath) -> BidirectionalPath {
        let graph = self.graph();
        let size = path.size();
        let bad_gap = |i| {
            graph.edge_end(path.at(i - 1)) != graph.edge_start(path.at(i))
                && !path.gap_at(i).is_final
        };
        if !(1..size).any(bad_gap) {
            return path.clone();
        }
        assert_eq!(path.gap_at(0), Gap::default());
        let result = BidirectionalPath::new();
        result.push_back(graph, path.at(0), Gap::default());
        for i in 1..size {
            let gap = if bad_gap(i) {
                self.close_gap(path, i, &result)
            } else {
                path.gap_at(i)
            };
            result.push_back(graph, path.at(i), gap);
        }
        result
    }
}

pub trait TargetEdgeGapCloser {
    fn graph(&self) -> &PathGraph;

    fn close_gap_to_edge(&self, target_edge: EdgeId, gap: &Gap, path: &BidirectionalPath) -> Gap;
}

impl<T: TargetEdgeGapCloser> PathGapCloser for T {
    fn graph(&self) -> &PathGraph {
        TargetEdgeGapCloser::graph(self)
    }

    fn close_gap(
        &self,
        original: &BidirectionalPath,
        position: usize,
        path: &BidirectionalPath,
    ) -> Gap {
        self.close_gap_to_edge(original.at(position), &original.gap_at(position), path)
    }
}

type PathsT = [Vec<EdgeId>];

struct GapSearch<'g> {
    graph: &'g PathGraph,
    max_path_len: usize,
    min_gap: i32,
}

impl<'g> GapSearch<'g> {
    fn new(graph: &'g PathGraph, max_path_len: usize) -> Self {
        Self {
            graph,
            max_path_len,
            min_gap: (graph.master().k() as i32).wrapping_add(10),
        }
    }

    fn find_paths(&self, start: VertexId, end: VertexId) -> Option<PathStorageCallback> {
        let mut paths = PathStorageCallback::new(self.graph);
        let status = process_paths(
            self.graph,
            0,
            self.max_path_len,
            start,
            end,
            &mut paths,
            usize::MAX,
        );
        (status == 0).then_some(paths)
    }
}

pub struct PathExtenderGapCloser<'g, F> {
    graph: &'g PathGraph,
    grow_step: RefCell<F>,
}

impl<'g, F: FnMut(&BidirectionalPath) -> bool> PathExtenderGapCloser<'g, F> {
    pub fn new(graph: &'g PathGraph, _max_path_len: usize, grow_step: F) -> Self {
        Self {
            graph,
            grow_step: RefCell::new(grow_step),
        }
    }
}

impl<F: FnMut(&BidirectionalPath) -> bool> TargetEdgeGapCloser for PathExtenderGapCloser<'_, F> {
    fn graph(&self) -> &PathGraph {
        self.graph
    }

    fn close_gap_to_edge(&self, target: EdgeId, orig_gap: &Gap, result: &BidirectionalPath) -> Gap {
        let end = self.graph.edge_start(target);
        let mut added = 0usize;
        let mut grow_step = self.grow_step.borrow_mut();
        while self.graph.edge_end(result.back()) != end {
            if !grow_step(result) {
                break;
            }
            added += self.graph.edge_length(result.back());
        }
        Gap::with_details(
            orig_gap.gap.wrapping_sub(added as i32),
            Trash {
                previous: 0,
                current: orig_gap.trash.current,
            },
            false,
            None,
        )
    }
}

pub struct MatePairGapCloser<'g, 'l> {
    search: GapSearch<'g>,
    library: PairedLibrary<'l>,
    storage: &'g ScaffoldingUniqueEdgeStorage,
}

impl<'g, 'l> MatePairGapCloser<'g, 'l> {
    const WEIGHT_PRIORITY: f64 = 5.0;

    pub fn new(
        graph: &'g PathGraph,
        max_path_len: usize,
        library: PairedLibrary<'l>,
        storage: &'g ScaffoldingUniqueEdgeStorage,
    ) -> Self {
        Self {
            search: GapSearch::new(graph, max_path_len),
            library,
            storage,
        }
    }

    fn find_next(
        &self,
        path: &BidirectionalPath,
        present: &BTreeSet<EdgeId>,
        last: VertexId,
        target: EdgeId,
    ) -> Option<EdgeId> {
        let graph = self.search.graph;
        let candidates: BTreeSet<_> = graph
            .outgoing_edges(last)
            .filter(|edge| present.contains(edge))
            .collect();
        if candidates.len() <= 1 {
            return candidates.first().copied().filter(|&edge| edge != target);
        }
        let last_unique = path
            .iter()
            .rev()
            .find(|&edge| self.storage.is_unique(edge))?;
        let mut scores: Vec<_> = candidates
            .into_iter()
            .map(|edge| {
                let mut distances = Vec::new();
                let mut weights = Vec::new();
                self.library
                    .count_distances(last_unique, edge, &mut distances, &mut weights);
                let support = weights.into_iter().sum::<f64>() / graph.edge_length(edge) as f64;
                (edge, support)
            })
            .collect();
        scores.sort_by(|first, second| second.1.total_cmp(&first.1));
        let (edge, score) = scores[0];
        (score > scores[1].1 * Self::WEIGHT_PRIORITY && edge != target).then_some(edge)
    }
}

impl TargetEdgeGapCloser for MatePairGapCloser<'_, '_> {
    fn graph(&self) -> &PathGraph {
        self.search.graph
    }

    fn close_gap_to_edge(
        &self,
        target_edge: EdgeId,
        orig_gap: &Gap,
        path: &BidirectionalPath,
    ) -> Gap {
        if orig_gap.gap <= self.search.min_gap || orig_gap.trash.previous > 0 {
            return orig_gap.clone();
        }
        let graph = self.search.graph;
        let target = graph.edge_start(target_edge);
        let mut last = graph.edge_end(path.back());
        let Some(paths) = self.search.find_paths(last, target) else {
            return orig_gap.clone();
        };
        let present: BTreeSet<_> = paths.paths().iter().flatten().copied().collect();
        let mut addition = Vec::new();
        let mut total = 0;
        while let Some(edge) = self.find_next(path, &present, last, target_edge) {
            last = graph.edge_end(edge);
            addition.push(edge);
            total += graph.edge_length(edge);
            if total > self.search.max_path_len {
                return orig_gap.clone();
            }
        }
        let length = cumulative_length(graph, &addition) as i32;
        let mut gap = orig_gap.gap.wrapping_sub(length);
        if gap < self.search.min_gap && !addition.is_empty() {
            gap = if last != target {
                self.search.min_gap
            } else {
                0
            };
        }
        for edge in addition {
            path.push_back(graph, edge, Gap::default());
        }
        Gap::with_details(gap, Trash::default(), false, None)
    }
}

pub struct DijkstraGapCloser<'g> {
    search: GapSearch<'g>,
}

impl<'g> DijkstraGapCloser<'g> {
    pub fn new(graph: &'g PathGraph, max_path_len: usize) -> Self {
        Self {
            search: GapSearch::new(graph, max_path_len),
        }
    }

    fn min_path_length(&self, paths: &PathsT) -> usize {
        paths
            .iter()
            .map(|path| cumulative_length(self.search.graph, path))
            .min()
            .expect("at least one path")
    }

    fn min_path_size(paths: &PathsT) -> usize {
        paths.iter().map(Vec::len).min().expect("at least one path")
    }

    fn lcp(paths: &PathsT) -> &[EdgeId] {
        let first = &paths[0];
        let length = (0..Self::min_path_size(paths))
            .take_while(|&i| paths[1..].iter().all(|path| path[i] == first[i]))
            .count();
        &first[..length]
    }

    fn count_edges_quantity(&self, paths: &PathsT, length_limit: usize) -> BTreeMap<EdgeId, usize> {
        let mut counts = BTreeMap::new();
        for path in paths {
            let edges: BTreeSet<_> = path.iter().copied().collect();
            for edge in edges {
                if self.search.graph.edge_length(edge) >= length_limit {
                    *counts.entry(edge).or_default() += 1;
                }
            }
        }
        counts
    }

    fn fill_with_multiple_paths(&self, paths: &PathsT, result: &BidirectionalPath) -> Gap {
        let graph = self.search.graph;
        let prefix = Self::lcp(paths);
        if prefix.is_empty() {
            return Gap::invalid();
        }
        for &edge in prefix {
            result.push_back(graph, edge, Gap::default());
        }
        let gap = self
            .search
            .min_gap
            .max((self.min_path_length(paths) - cumulative_length(graph, prefix)) as i32);
        Gap::with_details(gap, Trash::default(), false, None)
    }

    fn fill_with_bridge(&self, orig_gap: &Gap, paths: &PathsT, result: &BidirectionalPath) -> Gap {
        let graph = self.search.graph;
        let counts = self.count_edges_quantity(paths, 300);
        let mut bridges: Vec<_> = counts
            .into_iter()
            .filter_map(|(edge, count)| (count == paths.len()).then_some(edge))
            .collect();
        libstdcxx_sort_by(&mut bridges, |&first, &second| {
            graph.edge_length(first) > graph.edge_length(second)
        });
        let Some(&bridge) = bridges.first() else {
            return orig_gap.clone();
        };
        assert!(orig_gap.gap >= 0 && orig_gap.no_trash());
        let mut min_before = orig_gap.gap;
        let mut min_after = orig_gap.gap;
        for path in paths {
            let before = path
                .iter()
                .take_while(|&&edge| edge != bridge)
                .map(|&edge| graph.edge_length(edge))
                .sum::<usize>();
            let after = cumulative_length(graph, path) - before - graph.edge_length(bridge);
            min_before = min_before.min(before as i32);
            min_after = min_after.min(after as i32);
        }
        let before = min_before.max(self.search.min_gap);
        let after = min_after.max(self.search.min_gap);
        result.push_back(
            graph,
            bridge,
            Gap::with_details(before, Trash::default(), false, None),
        );
        Gap::with_details(after, Trash::default(), false, None)
    }
}

impl TargetEdgeGapCloser for DijkstraGapCloser<'_> {
    fn graph(&self) -> &PathGraph {
        self.search.graph
    }

    fn close_gap_to_edge(&self, target: EdgeId, orig_gap: &Gap, result: &BidirectionalPath) -> Gap {
        let graph = self.search.graph;
        let Some(paths) = self
            .search
            .find_paths(graph.edge_end(result.back()), graph.edge_start(target))
        else {
            return orig_gap.clone();
        };
        match paths.paths() {
            [] => orig_gap.clone(),
            [path] => {
                for &edge in path {
                    result.push_back(graph, edge, Gap::default());
                }
                Gap::default()
            }
            paths => {
                let gap = self.fill_with_multiple_paths(paths, result);
                if gap == Gap::invalid() {
                    self.fill_with_bridge(orig_gap, paths, result)
                } else {
                    gap
                }
            }
        }
    }
}

pub struct PathPolisher<'g, 'p> {
    graph: &'g PathGraph,
    gap_closers: Vec<Box<dyn PathGapCloser + 'p>>,
}

impl<'g, 'p> PathPolisher<'g, 'p> {
    const MAX_POLISH_ATTEMPTS: usize = 5;

    pub fn new(graph: &'g PathGraph, gap_closers: Vec<Box<dyn PathGapCloser + 'p>>) -> Self {
        Self { graph, gap_closers }
    }

    pub fn info_about_gaps(&self, result: &PathContainer, mut emit: impl FnMut(&str)) {
        for (path, _) in result {
            for i in 1..path.size() {
                let gap = path.gap_distance(i);
                if gap > 0 {
                    emit(&format!(
                        "Gap {gap} left between {} and {}",
                        path.at(i - 1),
                        path.at(i)
                    ));
                }
            }
        }
    }

    fn polish(&self, initial: &BidirectionalPath) -> BidirectionalPath {
        let mut path = initial.clone();
        if initial.is_empty() {
            return path;
        }
        let mut previous = path.size();
        for _ in 0..=Self::MAX_POLISH_ATTEMPTS {
            let mut changed = false;
            for closer in &self.gap_closers {
                path = closer.close_gaps(&path);
                let size = path.size();
                if size != previous {
                    changed = true;
                    previous = size;
                    break;
                }
            }
            if !changed {
                break;
            }
        }
        path
    }

    pub fn polish_paths(&self, paths: &PathContainer) -> PathContainer {
        let mut result = PathContainer::new();
        for (path, _) in paths {
            let path = self.polish(path);
            let conjugate = self.polish(&path.conjugate(self.graph));
            let forward = conjugate.clone_conjugate(self.graph);
            result.add_pair(forward, conjugate);
        }
        result
    }
}
