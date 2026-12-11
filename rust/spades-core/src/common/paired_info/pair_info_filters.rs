// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::math::xmath::ge;

use super::histogram::HistogramWithWeight;
use super::index_point::{DeWeight, PairInfo, Point, backward_info};
use super::paired_info::PairedInfoIndex;
use super::paired_info_helpers::pairs;

type Graph = GraphCore<DeBruijnDataMaster>;

pub trait AbstractPairInfoChecker: Sync {
    fn check(&self, _first: EdgeId, _second: EdgeId, _point: Point) -> bool {
        true
    }

    fn check_pair(&self, _first: EdgeId, _second: EdgeId) -> bool {
        true
    }
}

#[derive(Default)]
pub struct AcceptAllPairInfo;
impl AbstractPairInfoChecker for AcceptAllPairInfo {}

pub struct PairInfoWeightChecker {
    weight_threshold: DeWeight,
}

impl PairInfoWeightChecker {
    pub fn new(_graph: &Graph, weight_threshold: f64) -> Self {
        Self {
            weight_threshold: weight_threshold.into(),
        }
    }
}

impl AbstractPairInfoChecker for PairInfoWeightChecker {
    fn check(&self, _first: EdgeId, _second: EdgeId, point: Point) -> bool {
        ge(f32::from(point.weight), f32::from(self.weight_threshold))
    }
}

pub struct PairInfoWeightCheckerWithCoverage<'g> {
    graph: &'g Graph,
    weight_threshold: DeWeight,
}

impl<'g> PairInfoWeightCheckerWithCoverage<'g> {
    pub fn new(graph: &'g Graph, weight_threshold: f64) -> Self {
        Self {
            graph,
            weight_threshold: weight_threshold.into(),
        }
    }
}

impl AbstractPairInfoChecker for PairInfoWeightCheckerWithCoverage<'_> {
    fn check(&self, first: EdgeId, second: EdgeId, point: Point) -> bool {
        let weight = f64::from(point.weight);
        ge(weight, f64::from(self.weight_threshold))
            || ge(weight, 0.1 * CoverageIndex.coverage(self.graph, first))
            || ge(weight, 0.1 * CoverageIndex.coverage(self.graph, second))
    }
}

pub struct AmbiguousPairInfoChecker<'a> {
    graph: &'a Graph,
    index: &'a PairedInfoIndex,
    standard_filter: &'a dyn AbstractPairInfoChecker,
    haplome_threshold: f64,
    relative_length_threshold: f64,
}

impl<'a> AmbiguousPairInfoChecker<'a> {
    pub fn new(
        graph: &'a Graph,
        index: &'a PairedInfoIndex,
        standard_filter: &'a dyn AbstractPairInfoChecker,
        haplome_threshold: f64,
        relative_length_threshold: f64,
        _relative_sequence_threshold: f64,
    ) -> Self {
        Self {
            graph,
            index,
            standard_filter,
            haplome_threshold,
            relative_length_threshold,
        }
    }

    fn is_edge_one_haplome(&self, edge: EdgeId) -> bool {
        CoverageIndex.coverage(self.graph, edge) < 1.5 * self.haplome_threshold
    }

    fn is_pair_info_good(&self, first: EdgeId, second: EdgeId) -> bool {
        self.index.get(self.graph, first, second).size() <= 1
    }

    fn edges_are_from_simple_bulge_with_ambiguous_info(&self, info: &PairInfo<EdgeId>) -> bool {
        let (first, second) = (info.first, info.second);
        if self.graph.conjugate_edge(first) == second
            || !self.is_edge_one_haplome(first)
            || !self.is_edge_one_haplome(second)
        {
            return false;
        }
        let Some(first_alt) = self.get_other_side_of_simple_bulge(first) else {
            return false;
        };
        let Some(second_alt) = self.get_other_side_of_simple_bulge(second) else {
            return false;
        };
        self.is_edge_one_haplome(first_alt)
            && self.is_edge_one_haplome(second_alt)
            && self.is_pair_info_good(first, second_alt)
            && self.is_pair_info_good(first_alt, second)
            && self.is_pair_info_good(first_alt, second_alt)
    }

    fn get_pair_info_weight(&self, first: EdgeId, second: EdgeId) -> f32 {
        let hist = self.index.get(self.graph, first, second);
        if hist.size() == 1 {
            f32::from(hist.min().expect("paired histogram point").weight)
        } else {
            0.0
        }
    }

    fn inner_check(&self, info: &PairInfo<EdgeId>) -> bool {
        let (first, second) = (info.first, info.second);
        let first_alt = self
            .get_other_side_of_simple_bulge(first)
            .expect("first alternative bulge edge");
        let second_alt = self
            .get_other_side_of_simple_bulge(second)
            .expect("second alternative bulge edge");

        let direct_weight = self.get_pair_info_weight(first, second)
            + self.get_pair_info_weight(first_alt, second_alt);
        let reverse_weight = self.get_pair_info_weight(first, second_alt)
            + self.get_pair_info_weight(first_alt, second);
        direct_weight > reverse_weight
    }

    fn get_other_side_of_simple_bulge(&self, edge: EdgeId) -> Option<EdgeId> {
        let start = self.graph.edge_start(edge);
        let end = self.graph.edge_end(edge);
        let edge_length = self.graph.edge_length(edge);
        self.graph.outgoing_edges(start).find(|&alternative| {
            if edge == alternative || self.graph.edge_end(alternative) != end {
                return false;
            }
            let alternative_length = self.graph.edge_length(alternative);
            edge_length.min(alternative_length) as f64 / edge_length.max(alternative_length) as f64
                >= self.relative_length_threshold
        })
    }
}

impl AbstractPairInfoChecker for AmbiguousPairInfoChecker<'_> {
    fn check(&self, first: EdgeId, second: EdgeId, point: Point) -> bool {
        let info = PairInfo::new(first, second, point);
        if self.edges_are_from_simple_bulge_with_ambiguous_info(&info) {
            return self.inner_check(&info);
        }
        let backward = backward_info(&info);
        if self.edges_are_from_simple_bulge_with_ambiguous_info(&backward) {
            return self.inner_check(&backward);
        }
        self.standard_filter.check(first, second, point)
    }
}

pub struct PairInfoFilter<'a> {
    checker: &'a dyn AbstractPairInfoChecker,
}

impl<'a> PairInfoFilter<'a> {
    pub fn new(checker: &'a dyn AbstractPairInfoChecker) -> Self {
        Self { checker }
    }

    pub fn filter(&self, graph: &Graph, index: &mut PairedInfoIndex) {
        let edge_pairs: Vec<_> = pairs(index, graph)
            .map(|(pair, _)| pair)
            .filter(|&(first, second)| self.checker.check_pair(first, second))
            .collect();
        for (first, second) in edge_pairs {
            let removed: HistogramWithWeight = index
                .get(graph, first, second)
                .iter()
                .filter(|&point| !self.checker.check(first, second, point))
                .collect();
            for point in &removed {
                index.remove_point(graph, first, second, *point);
            }
        }
    }
}
