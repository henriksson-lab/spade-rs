// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::coverage::CoverageIndex;
use super::debruijn_data::DeBruijnDataMaster;
use super::directions::DirectedGraph;
use super::graph_core::{EdgeId, GraphCore};

pub trait GraphStatistics: DirectedGraph {
    fn edges(&self) -> impl Iterator<Item = Self::EdgeId> + '_;
    fn canonical_edges(&self) -> impl Iterator<Item = Self::EdgeId> + '_;
    fn length(&self, edge: Self::EdgeId) -> usize;
    fn coverage(&self, edge: Self::EdgeId) -> f64;
}

impl GraphStatistics for GraphCore<DeBruijnDataMaster> {
    fn edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        GraphCore::edges(self)
    }

    fn canonical_edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        GraphCore::canonical_edges(self)
    }

    fn length(&self, edge: EdgeId) -> usize {
        self.edge_length(edge)
    }

    fn coverage(&self, edge: EdgeId) -> f64 {
        CoverageIndex.coverage(self, edge)
    }
}

pub struct AvgCoverageCounter<'a, G> {
    graph: &'a G,
    min_length: usize,
}

impl<'a, G: GraphStatistics> AvgCoverageCounter<'a, G> {
    /// The upstream default for `min_length` is zero.
    pub fn new(graph: &'a G, min_length: usize) -> Self {
        Self { graph, min_length }
    }

    pub fn count(&self) -> f64 {
        let mut coverage = 0.0;
        let mut length = 0_usize;
        for edge in self.graph.edges() {
            let edge_length = self.graph.length(edge);
            if edge_length < self.min_length {
                continue;
            }
            coverage += self.graph.coverage(edge) * edge_length as f64;
            length = length.wrapping_add(edge_length);
        }
        if length == 0 {
            return 0.0;
        }
        coverage / length as f64
    }
}

pub struct CumulativeLengthCounter<'a, G> {
    graph: &'a G,
    min_length: usize,
}

impl<'a, G: GraphStatistics> CumulativeLengthCounter<'a, G> {
    /// The upstream default for `min_length` is zero.
    pub fn new(graph: &'a G, min_length: usize) -> Self {
        Self { graph, min_length }
    }

    /// The upstream default for `canonical_only` is true.
    pub fn count(&self, canonical_only: bool) -> usize {
        let mut length = 0_usize;
        if canonical_only {
            for edge in self.graph.canonical_edges() {
                let edge_length = self.graph.length(edge);
                if edge_length < self.min_length {
                    continue;
                }
                length = length.wrapping_add(edge_length);
            }
        } else {
            for edge in self.graph.edges() {
                let edge_length = self.graph.length(edge);
                if edge_length < self.min_length {
                    continue;
                }
                length = length.wrapping_add(edge_length);
            }
        }
        length
    }
}

pub fn cumulative_length<G: GraphStatistics>(graph: &G, path: &[G::EdgeId]) -> usize {
    let mut length = 0_usize;
    for &edge in path {
        length = length.wrapping_add(graph.length(edge));
    }
    length
}

pub fn avg_coverage<G: GraphStatistics>(graph: &G, path: &[G::EdgeId]) -> f64 {
    let mut unnormalized_coverage = 0.0;
    let mut path_length = 0_usize;
    for &edge in path {
        let length = graph.length(edge);
        path_length = path_length.wrapping_add(length);
        unnormalized_coverage += graph.coverage(edge) * length as f64;
    }
    unnormalized_coverage / path_length as f64
}

pub fn nx<G: GraphStatistics>(graph: &G, percent: f64) -> usize {
    let mut sum_edge_length = 0_usize;
    let mut lengths = Vec::new();
    for edge in graph.edges() {
        let length = graph.length(edge);
        lengths.push(length);
        sum_edge_length = sum_edge_length.wrapping_add(length);
    }
    lengths.sort_unstable();
    let mut len_perc = (1.0 - percent * 0.01) * sum_edge_length as f64;
    for length in lengths {
        if length as f64 >= len_perc {
            return length;
        }
        len_perc -= length as f64;
    }
    0
}
