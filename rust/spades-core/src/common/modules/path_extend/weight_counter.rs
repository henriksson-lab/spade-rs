// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::sync::Arc;

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::bidirectional_path::{BidirectionalPath, PathGraph};
use crate::common::math::xmath::{eq, ge, gr};

use super::paired_library::{PairedInfoLibrary, PairedLibrary};

pub fn median(distances: &[i32], weights: &[f64], min: i32, max: i32) -> i32 {
    assert_eq!(distances.len(), weights.len());
    let values = || {
        distances
            .iter()
            .copied()
            .zip(weights.iter().copied())
            .filter(|&(distance, _)| (min..=max).contains(&distance))
    };
    let total = values().map(|(_, weight)| weight).sum::<f64>();
    if total == 0.0 {
        return 0;
    }

    let mut remaining = total;
    for (distance, weight) in values() {
        remaining -= weight;
        if remaining <= total / 2.0 {
            return distance;
        }
    }
    panic!("cannot find a median in the paired-info histogram")
}

#[derive(Clone, Copy, Debug)]
pub struct EdgeWithPairedInfo {
    pub index: usize,
    pub weight: f64,
}

impl EdgeWithPairedInfo {
    pub fn new(index: usize, weight: f64) -> Self {
        Self { index, weight }
    }
}

#[derive(Clone, Debug)]
pub struct EdgeWithDistance {
    pub edge: EdgeId,
    pub distance: i32,
    pub gap_sequence: Option<Vec<u8>>,
}

impl EdgeWithDistance {
    pub fn new(edge: EdgeId, distance: i32, gap_sequence: Option<Vec<u8>>) -> Self {
        Self {
            edge,
            distance,
            gap_sequence,
        }
    }

    pub fn copy_gap_seq(&self) -> Option<Vec<u8>> {
        self.gap_sequence.clone()
    }

    pub fn compare_by_distance(first: &Self, second: &Self) -> Ordering {
        second
            .distance
            .cmp(&first.distance)
            .then_with(|| first.edge.cmp(&second.edge))
    }
}

impl PartialEq for EdgeWithDistance {
    fn eq(&self, other: &Self) -> bool {
        (self.edge, self.distance) == (other.edge, other.distance)
    }
}

impl Eq for EdgeWithDistance {}

impl PartialOrd for EdgeWithDistance {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdgeWithDistance {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.edge, self.distance).cmp(&(other.edge, other.distance))
    }
}

pub trait IdealInfoProvider: Send + Sync {
    fn find_covered_edges(
        &self,
        path: &BidirectionalPath,
        candidate: EdgeId,
        gap: i32,
    ) -> Vec<EdgeWithPairedInfo>;
}

pub struct BasicIdealInfoProvider<'a> {
    library: PairedLibrary<'a>,
}

impl<'a> BasicIdealInfoProvider<'a> {
    pub fn new(library: PairedLibrary<'a>) -> Self {
        Self { library }
    }
}

impl IdealInfoProvider for BasicIdealInfoProvider<'_> {
    fn find_covered_edges(
        &self,
        path: &BidirectionalPath,
        candidate: EdgeId,
        gap: i32,
    ) -> Vec<EdgeWithPairedInfo> {
        let mut covered = Vec::new();
        for index in (0..path.size()).rev() {
            let distance = (path.length_at(index) as i32).wrapping_add(gap);
            let weight = self
                .library
                .ideal_paired_info(path.at(index), candidate, distance, false);
            if gr(weight, 0.0) {
                covered.push(EdgeWithPairedInfo::new(index, weight));
            }
        }
        covered
    }
}

pub trait WeightCounter: Send + Sync {
    fn pair_info_exist(&self, path: &BidirectionalPath, edge: EdgeId, gap: i32) -> BTreeSet<usize>;

    fn count_weight(
        &self,
        path: &BidirectionalPath,
        edge: EdgeId,
        excluded_edges: &BTreeSet<usize>,
        gap: i32,
    ) -> f64;

    fn paired_library(&self) -> &dyn PairedInfoLibrary;
}

pub type SharedIdealInfoProvider<'a> = Arc<dyn IdealInfoProvider + 'a>;
pub type SharedWeightCounter<'a> = Arc<dyn WeightCounter + 'a>;

struct WeightCounterBase<'a> {
    library: PairedLibrary<'a>,
    normalize_weight: bool,
    ideal_provider: SharedIdealInfoProvider<'a>,
}

impl<'a> WeightCounterBase<'a> {
    fn new(
        library: PairedLibrary<'a>,
        normalize_weight: bool,
        ideal_provider: Option<SharedIdealInfoProvider<'a>>,
    ) -> Self {
        let ideal_provider = ideal_provider
            .unwrap_or_else(|| Arc::new(BasicIdealInfoProvider::new(library.clone())));
        Self {
            library,
            normalize_weight,
            ideal_provider,
        }
    }

    fn actual_weight(
        &self,
        path: &BidirectionalPath,
        edge: EdgeId,
        covered: EdgeWithPairedInfo,
        gap: i32,
    ) -> f64 {
        let index = covered.index;
        let distance = (path.length_at(index) as i32).wrapping_add(gap);
        let weight = self
            .library
            .count_paired_info(path.at(index), edge, distance, false);
        if self.normalize_weight {
            weight / covered.weight
        } else {
            weight
        }
    }
}

pub struct ReadCountWeightCounter<'a> {
    base: WeightCounterBase<'a>,
}

impl<'a> ReadCountWeightCounter<'a> {
    pub fn new(
        _graph: &PathGraph,
        library: PairedLibrary<'a>,
        normalize_weight: bool,
        ideal_provider: Option<SharedIdealInfoProvider<'a>>,
    ) -> Self {
        Self {
            base: WeightCounterBase::new(library, normalize_weight, ideal_provider),
        }
    }

    fn count_lib(
        &self,
        path: &BidirectionalPath,
        edge: EdgeId,
        gap: i32,
    ) -> Vec<EdgeWithPairedInfo> {
        self.base
            .ideal_provider
            .find_covered_edges(path, edge, gap)
            .into_iter()
            .map(|covered| {
                EdgeWithPairedInfo::new(
                    covered.index,
                    self.base.actual_weight(path, edge, covered, gap),
                )
            })
            .collect()
    }
}

impl WeightCounter for ReadCountWeightCounter<'_> {
    fn count_weight(
        &self,
        path: &BidirectionalPath,
        edge: EdgeId,
        excluded_edges: &BTreeSet<usize>,
        gap: i32,
    ) -> f64 {
        self.count_lib(path, edge, gap)
            .iter()
            .filter(|covered| !excluded_edges.contains(&covered.index))
            .map(|covered| covered.weight)
            .sum()
    }

    fn pair_info_exist(&self, path: &BidirectionalPath, edge: EdgeId, gap: i32) -> BTreeSet<usize> {
        self.count_lib(path, edge, gap)
            .iter()
            .filter(|covered| gr(covered.weight, 0.0))
            .map(|covered| covered.index)
            .collect()
    }

    fn paired_library(&self) -> &dyn PairedInfoLibrary {
        self.base.library.as_ref()
    }
}

pub struct PathCoverWeightCounter<'a> {
    base: WeightCounterBase<'a>,
    single_threshold: f64,
}

impl<'a> PathCoverWeightCounter<'a> {
    pub fn new(
        _graph: &PathGraph,
        library: PairedLibrary<'a>,
        normalize_weight: bool,
        single_threshold: f64,
        ideal_provider: Option<SharedIdealInfoProvider<'a>>,
    ) -> Self {
        assert!(
            gr(single_threshold, 0.0),
            "paired-info threshold value not initialized"
        );
        Self {
            base: WeightCounterBase::new(library, normalize_weight, ideal_provider),
            single_threshold,
        }
    }

    fn total_ideal_non_excluded(covered: &[EdgeWithPairedInfo], excluded: &BTreeSet<usize>) -> f64 {
        covered
            .iter()
            .filter(|covered| !excluded.contains(&covered.index))
            .map(|covered| covered.weight)
            .sum()
    }

    fn count_lib(
        &self,
        path: &BidirectionalPath,
        edge: EdgeId,
        ideally_covered: &[EdgeWithPairedInfo],
        gap: i32,
    ) -> Vec<EdgeWithPairedInfo> {
        ideally_covered
            .iter()
            .copied()
            .filter(|&covered| {
                ge(
                    self.base.actual_weight(path, edge, covered, gap),
                    self.single_threshold,
                )
            })
            .collect()
    }
}

impl WeightCounter for PathCoverWeightCounter<'_> {
    fn count_weight(
        &self,
        path: &BidirectionalPath,
        edge: EdgeId,
        excluded_edges: &BTreeSet<usize>,
        gap: i32,
    ) -> f64 {
        let ideal_coverage = self.base.ideal_provider.find_covered_edges(path, edge, gap);
        let library_weight: f64 = self
            .count_lib(path, edge, &ideal_coverage, gap)
            .iter()
            .filter(|covered| !excluded_edges.contains(&covered.index))
            .map(|covered| covered.weight)
            .sum();
        let total_ideal_coverage = Self::total_ideal_non_excluded(&ideal_coverage, excluded_edges);
        if eq(total_ideal_coverage, 0.0) {
            0.0
        } else {
            library_weight / total_ideal_coverage
        }
    }

    fn pair_info_exist(&self, path: &BidirectionalPath, edge: EdgeId, gap: i32) -> BTreeSet<usize> {
        let ideal_coverage = self.base.ideal_provider.find_covered_edges(path, edge, gap);
        self.count_lib(path, edge, &ideal_coverage, gap)
            .iter()
            .filter(|covered| gr(covered.weight, 0.0))
            .map(|covered| covered.index)
            .collect()
    }

    fn paired_library(&self) -> &dyn PairedInfoLibrary {
        self.base.library.as_ref()
    }
}

pub struct CoverageAwareIdealInfoProvider<'a> {
    base: BasicIdealInfoProvider<'a>,
    graph: &'a PathGraph,
    k: usize,
    read_length: usize,
}

impl<'a> CoverageAwareIdealInfoProvider<'a> {
    const MAGIC_COEFF: f64 = 2.0;

    pub fn new(graph: &'a Graph, library: PairedLibrary<'a>, read_length: usize) -> Self {
        Self {
            base: BasicIdealInfoProvider::new(library),
            graph,
            k: graph.k() as usize,
            read_length,
        }
    }

    pub fn estimate_path_coverage(&self, path: &BidirectionalPath) -> f64 {
        assert!(
            !path.is_empty(),
            "cannot estimate coverage of an empty path"
        );
        path.iter()
            .map(|edge| CoverageIndex.coverage(self.graph, edge))
            .fold(f64::MAX, |estimate, coverage| coverage.min(estimate))
    }

    fn adjusted_covered_edges(
        &self,
        path: &BidirectionalPath,
        candidate: EdgeId,
        gap: i32,
        estimated_coverage: f64,
    ) -> Vec<EdgeWithPairedInfo> {
        assert_ne!(self.read_length, usize::MAX);
        let estimated_coverage = estimated_coverage.max(1.0);
        let coefficient = if self.read_length > self.k {
            estimated_coverage / ((self.read_length as f64 - self.k as f64) * Self::MAGIC_COEFF)
        } else {
            estimated_coverage
        };
        let mut edges = self.base.find_covered_edges(path, candidate, gap);
        for covered in &mut edges {
            covered.weight *= coefficient;
        }
        edges
    }
}

impl IdealInfoProvider for CoverageAwareIdealInfoProvider<'_> {
    fn find_covered_edges(
        &self,
        path: &BidirectionalPath,
        candidate: EdgeId,
        gap: i32,
    ) -> Vec<EdgeWithPairedInfo> {
        self.adjusted_covered_edges(path, candidate, gap, self.estimate_path_coverage(path))
    }
}

pub struct GlobalCoverageAwareIdealInfoProvider<'a> {
    base: CoverageAwareIdealInfoProvider<'a>,
    library_coverage: f64,
}

impl<'a> GlobalCoverageAwareIdealInfoProvider<'a> {
    pub fn new(
        graph: &'a Graph,
        library: PairedLibrary<'a>,
        read_length: usize,
        library_coverage: f64,
    ) -> Self {
        Self {
            base: CoverageAwareIdealInfoProvider::new(graph, library, read_length),
            library_coverage,
        }
    }

    pub fn estimate_path_coverage(&self, _: &BidirectionalPath) -> f64 {
        self.library_coverage
    }
}

impl IdealInfoProvider for GlobalCoverageAwareIdealInfoProvider<'_> {
    fn find_covered_edges(
        &self,
        path: &BidirectionalPath,
        candidate: EdgeId,
        gap: i32,
    ) -> Vec<EdgeWithPairedInfo> {
        self.base
            .adjusted_covered_edges(path, candidate, gap, self.estimate_path_coverage(path))
    }
}
