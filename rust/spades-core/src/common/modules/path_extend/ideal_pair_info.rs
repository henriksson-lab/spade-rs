// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, HashMap};
use std::sync::RwLock;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::bidirectional_path::PathGraph;

pub struct IdealPairInfoCounter<'g> {
    graph: &'g PathGraph,
    k: usize,
    read_size: usize,
    insert_size_distribution: Vec<(i32, f64)>,
    not_total_weights_right: Vec<f64>,
    not_total_weights_left: Vec<f64>,
    paired_info: RwLock<HashMap<(usize, usize, i32), f64>>,
}

impl<'g> IdealPairInfoCounter<'g> {
    pub fn new(
        graph: &'g Graph,
        d_min: i32,
        d_max: i32,
        read_size: usize,
        insert_size_distribution: &BTreeMap<i32, usize>,
    ) -> Self {
        let total = insert_size_distribution
            .values()
            .fold(0usize, |total, &count| total.wrapping_add(count));
        let distribution = insert_size_distribution
            .iter()
            .filter(|&(&distance, _)| (d_min.max(0)..=d_max).contains(&distance))
            .map(|(&distance, &count)| (distance, count as f64 / total as f64))
            .collect();
        let mut counter = Self {
            graph,
            k: graph.k() as usize,
            read_size,
            insert_size_distribution: distribution,
            not_total_weights_right: vec![0.0],
            not_total_weights_left: vec![0.0],
            paired_info: RwLock::default(),
        };
        counter.precalculate_not_total_reads_weight();
        counter
    }

    pub fn ideal_paired_info(
        &self,
        first: EdgeId,
        second: EdgeId,
        distance: i32,
        additive: bool,
    ) -> f64 {
        let len1 = self.graph.edge_length(first);
        let len2 = self.graph.edge_length(second);
        // Upstream shares the first cached result between both additive modes.
        let key = (len1, len2, distance);
        if let Some(&cached) = self
            .paired_info
            .read()
            .expect("ideal pair info cache")
            .get(&key)
        {
            return cached;
        }
        let value = self.ideal_paired_info_for_lengths(len1, len2, distance, additive);
        *self
            .paired_info
            .write()
            .expect("ideal pair info cache")
            .entry(key)
            .or_insert(value)
    }

    pub fn ideal_paired_info_for_lengths(
        &self,
        len1: usize,
        len2: usize,
        distance: i32,
        additive: bool,
    ) -> f64 {
        let mut result = 0.0;
        for &(insert_size, probability) in &self.insert_size_distribution {
            if probability > 0.0 {
                result +=
                    probability * self.ideal_reads(len1, len2, distance, insert_size, additive);
            }
        }
        result
    }

    fn ideal_reads(
        &self,
        len1: usize,
        len2: usize,
        distance: i32,
        insert_size: i32,
        additive: bool,
    ) -> f64 {
        let (mut len1, mut len2) = (i64::from(len1 as i32), i64::from(len2 as i32));
        let insert_size = i64::from(insert_size);
        let k = i64::from(self.k as i32);
        let read_size = i64::from(self.read_size as i32);
        if distance == 0 {
            return (len1 - insert_size + 2 * read_size - 2 - k + 1) as f64;
        }
        if distance < 0 {
            std::mem::swap(&mut len1, &mut len2);
        }

        let gap = i64::from(distance).abs() - len1;
        let right_long = insert_size - read_size - 1;
        let right_short = gap + len2 - 1;
        let left_short = gap + k + 1 - read_size;
        let left_long = insert_size - read_size - len1 - read_size + k + 1;
        let right = right_long.min(right_short);
        let left = left_short.max(left_long);
        let mut weight = (right - left + 1).max(0) as f64;
        if additive {
            let right_edge = (gap + len2 - read_size + k).min(right_long);
            let left_edge = left_long.max(gap);
            let right_partial = (right - right_edge).max(0) as usize;
            let left_partial = (left_edge - left).max(0) as usize;
            let right_index = right_partial.min(self.not_total_weights_right.len() - 1);
            let left_index = left_partial.min(self.not_total_weights_left.len() - 1);
            weight = weight
                - self.not_total_weights_right[right_index]
                - self.not_total_weights_left[left_index];
        }
        weight.max(0.0)
    }

    fn precalculate_not_total_reads_weight(&mut self) {
        for i in 1..=self.read_size.saturating_sub(self.k) {
            let right = (i as f64 + self.k as f64 / 2.0) / self.read_size as f64;
            let left = 1.0 - right;
            self.not_total_weights_right
                .push(self.not_total_weights_right[i - 1] + right);
            self.not_total_weights_left
                .push(self.not_total_weights_left[i - 1] + left);
        }
    }
}
