// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::bidirectional_path::PathGraph;
use crate::common::library::library::SequencingLibrary;
use crate::common::library::library_data::LibraryData;
use crate::common::math::xmath::{ge, le};
use crate::common::paired_info::index_point::{IndexPoint, IndexPointTraits, rounded_d};
use crate::common::paired_info::paired_info::PairedIndex;

use super::ideal_pair_info::IdealPairInfoCounter;

#[derive(Clone, Copy, Debug)]
pub struct PairedLibraryStats {
    pub insert_size: usize,
    pub is_min: usize,
    pub is_max: usize,
    pub read_length: usize,
    pub is_var: f64,
    pub is_mate_pairs: bool,
}

pub type PairedLibrary<'a> = Arc<dyn PairedInfoLibrary + 'a>;

pub trait PairedInfoLibrary: Send + Sync {
    fn find_jump_edges(
        &self,
        edge: EdgeId,
        result: &mut BTreeSet<EdgeId>,
        min_dist: i32,
        max_dist: i32,
        min_len: usize,
    ) -> usize;

    fn count_distances(
        &self,
        first: EdgeId,
        second: EdgeId,
        dist: &mut Vec<i32>,
        weights: &mut Vec<f64>,
    );

    fn count_paired_info(
        &self,
        first: EdgeId,
        second: EdgeId,
        distance: i32,
        from_interval: bool,
    ) -> f64;

    fn count_paired_info_in_range(
        &self,
        first: EdgeId,
        second: EdgeId,
        dist_min: i32,
        dist_max: i32,
    ) -> f64;

    fn ideal_paired_info(
        &self,
        first: EdgeId,
        second: EdgeId,
        distance: i32,
        additive: bool,
    ) -> f64;

    fn stats(&self) -> PairedLibraryStats;

    fn get_is(&self) -> usize {
        self.stats().insert_size
    }

    fn get_is_min(&self) -> usize {
        self.stats().is_min
    }

    fn get_is_max(&self) -> usize {
        self.stats().is_max
    }

    fn get_rl(&self) -> usize {
        self.stats().read_length
    }

    fn get_is_var(&self) -> f64 {
        self.stats().is_var
    }

    fn is_mp(&self) -> bool {
        self.stats().is_mate_pairs
    }

    fn size(&self) -> usize;
}

pub struct PairedInfoLibraryWithIndex<'a, T: IndexPointTraits> {
    graph: &'a PathGraph,
    index: &'a PairedIndex<T>,
    stats: PairedLibraryStats,
    ideal_pi_counter: IdealPairInfoCounter<'a>,
}

impl<'a, T: IndexPointTraits> PairedInfoLibraryWithIndex<'a, T> {
    pub fn new(
        graph: &'a Graph,
        stats: PairedLibraryStats,
        index: &'a PairedIndex<T>,
        insert_size_distribution: &BTreeMap<i32, usize>,
    ) -> Self {
        Self {
            graph,
            index,
            stats,
            ideal_pi_counter: IdealPairInfoCounter::new(
                graph,
                stats.is_min as i32,
                stats.is_max as i32,
                stats.read_length,
                insert_size_distribution,
            ),
        }
    }
}

impl<T: IndexPointTraits> PairedInfoLibrary for PairedInfoLibraryWithIndex<'_, T>
where
    T::Gapped: Sync,
{
    fn size(&self) -> usize {
        self.index.size()
    }

    fn stats(&self) -> PairedLibraryStats {
        self.stats
    }

    fn find_jump_edges(
        &self,
        edge: EdgeId,
        result: &mut BTreeSet<EdgeId>,
        min_dist: i32,
        max_dist: i32,
        min_len: usize,
    ) -> usize {
        result.clear();
        for (next, hist) in self.index.get_edge(self.graph, edge) {
            if next != edge
                && self.graph.edge_length(next) >= min_len
                && hist.into_iter().any(|point| {
                    let distance = point.distance();
                    le(distance, max_dist as f32) && ge(distance, min_dist as f32)
                })
            {
                result.insert(next);
            }
        }
        result.len()
    }

    fn count_distances(
        &self,
        first: EdgeId,
        second: EdgeId,
        distances: &mut Vec<i32>,
        weights: &mut Vec<f64>,
    ) {
        if first != second {
            for point in self.index.get(self.graph, first, second) {
                distances.push(rounded_d(&point));
                weights.push(f64::from(point.weight()));
            }
        }
    }

    fn count_paired_info(
        &self,
        first: EdgeId,
        second: EdgeId,
        distance: i32,
        from_interval: bool,
    ) -> f64 {
        let mut weight = 0.0;
        for point in self.index.get(self.graph, first, second) {
            let paired_distance = rounded_d(&point);
            let deviation = point.variance() as i32;
            let mut min_dist = distance.wrapping_sub(deviation);
            let mut max_dist = distance.wrapping_add(deviation);
            if from_interval {
                min_dist = min_dist
                    .wrapping_sub(self.stats.insert_size.wrapping_sub(self.stats.is_min) as i32);
                max_dist = max_dist
                    .wrapping_add(self.stats.is_max.wrapping_sub(self.stats.insert_size) as i32);
            }
            if (min_dist..=max_dist).contains(&paired_distance) {
                weight += f64::from(point.weight());
            }
        }
        weight
    }

    fn count_paired_info_in_range(
        &self,
        first: EdgeId,
        second: EdgeId,
        dist_min: i32,
        dist_max: i32,
    ) -> f64 {
        self.index
            .get(self.graph, first, second)
            .iter()
            .filter(|point| (dist_min..=dist_max).contains(&rounded_d(point)))
            .map(|point| f64::from(point.weight()))
            .sum()
    }

    fn ideal_paired_info(
        &self,
        first: EdgeId,
        second: EdgeId,
        distance: i32,
        additive: bool,
    ) -> f64 {
        self.ideal_pi_counter
            .ideal_paired_info(first, second, distance, additive)
    }
}

pub fn make_new_lib<'a, T: IndexPointTraits + 'a>(
    graph: &'a Graph,
    lib: &SequencingLibrary<LibraryData>,
    paired_index: &'a PairedIndex<T>,
) -> PairedLibrary<'a>
where
    T::Gapped: Sync,
{
    let data = lib.data();
    let stats = PairedLibraryStats {
        read_length: data.unmerged_read_length,
        insert_size: data.mean_insert_size as usize,
        is_min: (data.insert_size_left_quantile as i32).max(0) as usize,
        is_max: (data.insert_size_right_quantile as i32).max(0) as usize,
        is_var: data.insert_size_deviation,
        is_mate_pairs: lib.is_mate_pair(),
    };
    Arc::new(PairedInfoLibraryWithIndex::new(
        graph,
        stats,
        paired_index,
        &data.insert_size_distribution,
    ))
}
