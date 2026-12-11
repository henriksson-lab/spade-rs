// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;

use crate::common::assembly_graph::core::{
    basic_graph_stats::AvgCoverageCounter,
    graph::{EdgeId, Graph},
};

pub type Histogram = BTreeMap<usize, usize>;

pub struct ErroneousConnectionThresholdFinder<'a> {
    graph: &'a Graph,
    bucket_width: usize,
}

impl<'a> ErroneousConnectionThresholdFinder<'a> {
    pub fn new(graph: &'a Graph, bucket_width: usize) -> Self {
        Self {
            graph,
            bucket_width,
        }
    }

    fn is_interesting(&self, edge: EdgeId) -> bool {
        if self.graph.edge_length(edge) > self.graph.k() as usize + 1 {
            return false;
        }
        let start = self.graph.edge_start(edge);
        let end = self.graph.edge_end(edge);
        let n_out = self.graph.outgoing_edge_count(start);
        let n_in = self.graph.incoming_edge_count(end);
        if n_out < 2 || n_in < 2 {
            return false;
        }
        if n_out == 2 && n_in == 2 {
            let mut outgoing = self.graph.outgoing_edges(start);
            let mut incoming = self.graph.incoming_edges(end);
            let first_out = outgoing.next();
            let second_out = outgoing.next();
            let first_in = incoming.next();
            let second_in = incoming.next();
            // The upstream reversed-order branch tests the first outgoing edge twice.
            if (first_out == first_in && second_out == second_in) || first_out == second_in {
                return false;
            }
        }
        true
    }

    fn weight(value: usize, histogram: &Histogram, bucket_width: usize) -> f64 {
        (0..bucket_width.min(histogram.len().saturating_sub(value)))
            .map(|offset| {
                histogram
                    .get(&(value + offset))
                    .copied()
                    .unwrap_or(0)
                    .wrapping_mul((offset + 1).min(bucket_width - offset)) as f64
            })
            .sum()
    }

    pub fn avg_coverage(&self) -> f64 {
        let mut coverage = 0.0;
        let mut length = 0.0;
        for edge in self.graph.edges() {
            let edge_length = self.graph.edge_length(edge) as f64;
            coverage += self.graph.coverage(edge) * edge_length;
            length += edge_length;
        }
        coverage / length
    }

    pub fn construct_histogram(&self) -> Histogram {
        let mut histogram = Histogram::new();
        for edge in self.graph.edges() {
            if self.is_interesting(edge) {
                *histogram
                    .entry(self.graph.coverage(edge) as usize)
                    .or_default() += 1;
            }
        }
        histogram
    }

    pub fn find_threshold_from_histogram(&self, histogram: &Histogram) -> f64 {
        let average = AvgCoverageCounter::new(self.graph, 0).count();
        let bucket_width = if self.bucket_width == 0 {
            (0.3 * average + 5.0) as usize
        } else {
            self.bucket_width
        };
        let size = histogram
            .last_key_value()
            .map_or(0, |(&coverage, _)| coverage + 1);
        let weight = |value| Self::weight(value, histogram, bucket_width);
        let mut count = 0;
        for i in 1..size.saturating_sub(bucket_width) {
            if weight(i) > weight(i - 1) {
                count += 1;
            }
            if i > bucket_width && weight(i - bucket_width) > weight(i - bucket_width - 1) {
                count -= 1;
            }
            if 2 * count >= bucket_width {
                return i as f64;
            }
        }
        0.1 * average
    }

    pub fn find_threshold(&self) -> f64 {
        let threshold = self.find_threshold_from_histogram(&self.construct_histogram());
        let average = self.avg_coverage();
        if average < threshold {
            threshold
        } else {
            average
        }
    }
}
