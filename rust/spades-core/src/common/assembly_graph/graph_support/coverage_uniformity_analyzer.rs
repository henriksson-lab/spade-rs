// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::paths::bidirectional_path::PathGraph;

pub struct CoverageUniformityAnalyzer<'g> {
    graph: &'g PathGraph,
    length_bound: usize,
}

impl<'g> CoverageUniformityAnalyzer<'g> {
    pub fn new(graph: &'g PathGraph, length_bound: usize) -> Self {
        Self {
            graph,
            length_bound,
        }
    }

    pub fn count_median_coverage(&self) -> f64 {
        let mut coverages = Vec::new();
        let mut total_length = 0;
        for edge in self.graph.edges() {
            let length = self.graph.edge_length(edge);
            if length > self.length_bound {
                coverages.push((CoverageIndex.coverage(self.graph, edge), length));
                total_length += length;
            }
        }
        Self::count_median_from_coverages(&mut coverages, total_length)
    }

    pub fn count_median_from_coverages(coverages: &mut [(f64, usize)], total_length: usize) -> f64 {
        if total_length == 0 {
            return -1.0;
        }
        coverages.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
        let mut i = 0;
        let mut length = 0;
        while length < total_length / 2 && i < coverages.len() {
            length += coverages[i].1;
            i += 1;
        }
        coverages[i.saturating_sub(1)].0
    }

    pub fn total_lengths_near_median(&self, allowed_variation: f64, median: f64) -> (usize, usize) {
        let mut lengths = (0, 0);
        let lower = median * (1.0 - allowed_variation);
        let upper = median * (1.0 + allowed_variation);
        for edge in self.graph.edges() {
            let length = self.graph.edge_length(edge);
            if length > self.length_bound {
                let coverage = CoverageIndex.coverage(self.graph, edge);
                if coverage < upper && coverage > lower {
                    lengths.0 += length;
                } else {
                    lengths.1 += length;
                }
            }
        }
        lengths
    }

    pub fn total_long_edge_length(&self) -> usize {
        self.graph
            .edges()
            .map(|edge| self.graph.edge_length(edge))
            .filter(|&length| length > self.length_bound)
            .sum()
    }

    pub fn uniformity_fraction(&self, allowed_variation: f64, median: f64) -> f64 {
        let (near, outside) = self.total_lengths_near_median(allowed_variation, median);
        let total = near + outside;
        if total == 0 {
            0.0
        } else {
            near as f64 / total as f64
        }
    }
}
