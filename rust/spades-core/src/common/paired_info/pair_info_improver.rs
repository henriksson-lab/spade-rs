// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::path_utils::get_all_paths_between_edges;
use crate::common::library::library::SequencingLibrary;
use crate::common::library::library_data::LibraryData;
use crate::common::math::xmath::{gr, le};
use crate::common::utils::perf::serial_time_trace::scope;

use super::distance_estimation::{Buffer, DistanceGraph, for_each_graph_edge};
use super::index_point::Point;
use super::paired_info::{MutablePairedInfoIndex, PairedInfoIndex};
use super::paired_info_helpers::half_pairs;
use super::split_path_constructor::SplitPathConstructor;

pub fn clusters_intersect(first: Point, second: Point) -> bool {
    let (a, b) = (f32::from(first.d), f32::from(second.d));
    le(a, b + first.var + second.var) && le(b, a + first.var + second.var)
}

pub fn check_non_intersecting_info(
    graph: &DistanceGraph,
    index: &PairedInfoIndex,
    first: EdgeId,
    second: EdgeId,
    point: Point,
) -> bool {
    index
        .get(graph, first, second)
        .iter()
        .all(|other| !clusters_intersect(other, point))
}

pub fn add_non_intersecting_info(
    graph: &DistanceGraph,
    index: &mut PairedInfoIndex,
    first: EdgeId,
    second: EdgeId,
    point: Point,
) -> bool {
    if !check_non_intersecting_info(graph, index, first, second, point) {
        return false;
    }
    index.add(graph, first, second, point);
    true
}

pub struct PairInfoImprover<'a> {
    graph: &'a DistanceGraph,
    index: &'a mut PairedInfoIndex,
    lib: &'a SequencingLibrary<LibraryData>,
    k: usize,
    max_repeat_length: usize,
}

impl<'a> PairInfoImprover<'a> {
    pub fn new(
        graph: &'a Graph,
        clustered_index: &'a mut PairedInfoIndex,
        lib: &'a SequencingLibrary<LibraryData>,
        max_repeat_length: usize,
    ) -> Self {
        Self {
            graph,
            index: clustered_index,
            lib,
            k: graph.k() as usize,
            max_repeat_length,
        }
    }

    pub fn improve_paired_info(&mut self, threads: usize) {
        let _trace = scope("PairInfoImprover", "");
        self.correct_paired_info(threads);
        self.correct_paired_info(threads);
    }

    fn correct_paired_info(&mut self, threads: usize) -> (usize, usize) {
        let removed = self.remove_contradictional(threads);
        let missing = self.fill_missing(threads);
        (missing, removed)
    }

    fn is_consistent(
        &self,
        _base: EdgeId,
        first: EdgeId,
        second: EdgeId,
        p1: Point,
        p2: Point,
    ) -> bool {
        let (d1, d2) = (f32::from(p1.d), f32::from(p2.d));
        if le(d1, 0.0) || le(d2, 0.0) || gr(d1, d2) {
            return true;
        }

        let distance = f64::from(d2 - d1);
        let length = self.graph.edge_length(first) as i32;
        let variance = f64::from(p1.var + p2.var);
        let length_f64 = f64::from(length);
        let paths_exist =
            |min, max| !get_all_paths_between_edges(self.graph, first, second, min, max).is_empty();
        if le(distance, length_f64 + variance) && le(length_f64, distance + variance) {
            self.graph.edge_end(first) == self.graph.edge_start(second)
                || paths_exist(0, (distance - length_f64 + variance).ceil() as usize)
        } else if gr(d2, d1 + length as f32) {
            paths_exist(
                (distance - length_f64 - variance).floor() as usize,
                (distance - length_f64 + variance).ceil() as usize,
            )
        } else {
            false
        }
    }

    fn find_inconsistent(&self, edge: EdgeId, to_remove: &Buffer) {
        for (first, hist1) in self.index.get_edge(self.graph, edge) {
            for (second, hist2) in self.index.get_edge(self.graph, edge) {
                if first == second {
                    continue;
                }
                for p1 in hist1.iter() {
                    for p2 in hist2.iter() {
                        if !self.is_consistent(edge, first, second, p1, p2) {
                            to_remove.add(
                                self.graph,
                                edge,
                                first,
                                if p1.lt(&p2) { p1 } else { p2 },
                            );
                        }
                    }
                }
            }
        }
    }

    fn remove_contradictional(&mut self, threads: usize) -> usize {
        let graph = self.graph;
        let buffer = Buffer::new();
        for_each_graph_edge(graph, threads, |edge| {
            if graph.edge_length(edge) >= self.max_repeat_length
                && self.index.contains_edge(graph, edge)
            {
                self.find_inconsistent(edge, &buffer);
            }
        });

        let mut to_remove = MutablePairedInfoIndex::new();
        to_remove.move_assign(&mut buffer.take());

        let mut removed = 0;
        for ((first, second), info) in half_pairs(&to_remove, graph) {
            removed += self.delete_if_exist(first, second, info);
        }
        removed
    }

    fn fill_missing(&mut self, threads: usize) -> usize {
        let graph = self.graph;
        let buffer = Buffer::new();
        let constructor = SplitPathConstructor::from_core(graph, self.k);
        let lib = self.lib.data();
        for_each_graph_edge(graph, threads, |edge| {
            let paths = constructor.convert_pi_to_split_paths(
                edge,
                self.index,
                lib.mean_insert_size,
                lib.insert_size_deviation,
            );
            for path in paths {
                for info in path.path {
                    if check_non_intersecting_info(
                        graph,
                        self.index,
                        info.first,
                        info.second,
                        info.point,
                    ) {
                        buffer.add(graph, info.first, info.second, info.point);
                    }
                }
            }
        });

        let mut incoming = buffer.take();
        let added = incoming.size();
        self.index.merge_assign(graph, &mut incoming);
        added
    }

    fn delete_if_exist(
        &mut self,
        first: EdgeId,
        second: EdgeId,
        points: impl IntoIterator<Item = Point>,
    ) -> usize {
        points
            .into_iter()
            .map(|point| self.index.remove_point(self.graph, first, second, point))
            .sum()
    }
}
