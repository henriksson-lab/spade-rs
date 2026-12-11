// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2014-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::Arc;

pub use crate::common::alignment::gap_info::GapDescription;
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::paths::bidirectional_path::PathGraph;
use crate::common::math::xmath::{gr, ls, round};
use crate::common::sequence::sequence::Sequence;

use super::overlap_analysis::SwOverlapAnalyzer;

pub const INVALID_GAP: i32 = GapDescription::INVALID_GAP;

pub trait GapAnalyzer: Send + Sync {
    fn fix_gap(&self, gap: &GapDescription) -> GapDescription;
}

pub type SharedGapAnalyzer<'a> = Arc<dyn GapAnalyzer + 'a>;

fn hamming_distance(first: &Sequence, second: &Sequence) -> usize {
    assert_eq!(first.size(), second.size());
    (0..first.size())
        .filter(|&index| first.get(index) != second.get(index))
        .count()
}

pub struct HammingGapAnalyzer<'g> {
    graph: &'g PathGraph,
    k: usize,
    min_gap_score: f64,
    short_overlap_threshold: usize,
    basic_overlap_length: usize,
}

impl<'g> HammingGapAnalyzer<'g> {
    const MIN_OVERLAP_COEFF: f64 = 0.05;

    pub fn new(
        graph: &'g Graph,
        min_gap_score: f64,
        short_overlap_threshold: usize,
        basic_overlap_length: usize,
    ) -> Self {
        Self {
            graph,
            k: graph.k() as usize,
            min_gap_score,
            short_overlap_threshold,
            basic_overlap_length,
        }
    }

    fn score_gap(first: &Sequence, second: &Sequence) -> f64 {
        1.0 - hamming_distance(first, second) as f64 / first.size() as f64
    }
}

impl GapAnalyzer for HammingGapAnalyzer<'_> {
    fn fix_gap(&self, gap: &GapDescription) -> GapDescription {
        assert!(gap.no_trim(), "gap trims are unsupported");
        if gap == &GapDescription::default() {
            return GapDescription::default();
        }

        let first = self.graph.edge_data(gap.left()).nucls();
        let second = self.graph.edge_data(gap.right()).nucls();
        let estimated = gap.estimated_dist();
        let inferred_overlap = if estimated < 0 {
            estimated.unsigned_abs() as usize
        } else {
            0
        };
        let maximum = self
            .basic_overlap_length
            .saturating_add(inferred_overlap)
            .min(
                self.k
                    + self
                        .graph
                        .edge_length(gap.left())
                        .min(self.graph.edge_length(gap.right())),
            );
        let minimum = (round(Self::MIN_OVERLAP_COEFF * inferred_overlap as f64) as usize).max(1);
        let mut best_score = self.min_gap_score;
        let mut fixed_gap = INVALID_GAP;
        for length in (minimum..=maximum).rev() {
            let score = Self::score_gap(
                &first.subseq_from(first.size() - length),
                &second.subseq(0, length),
            );
            if gr(score, best_score) {
                best_score = score;
                fixed_gap = -(length as i32);
            }

            // Check short overlaps only when no longer overlap was accepted.
            if length == self.short_overlap_threshold && fixed_gap != INVALID_GAP {
                break;
            }
        }

        if fixed_gap == INVALID_GAP {
            return GapDescription::default();
        }
        let mut fixed = gap.clone();
        fixed.set_estimated_dist(fixed_gap);
        fixed
    }
}

pub struct LaGapAnalyzer<'g> {
    graph: &'g PathGraph,
    k: usize,
    min_la_length: usize,
    flank_multiplication_coefficient: f64,
    flank_addition_coefficient: i32,
}

impl<'g> LaGapAnalyzer<'g> {
    const IDENTITY_RATIO: f64 = 0.9;
    const ESTIMATED_GAP_MULTIPLIER: f64 = 2.0;
    const GAP_ADDITIONAL_COEFFICIENT: usize = 30;

    pub fn new(
        graph: &'g Graph,
        min_la_length: usize,
        flank_multiplication_coefficient: f64,
        flank_addition_coefficient: i32,
    ) -> Self {
        Self {
            graph,
            k: graph.k() as usize,
            min_la_length,
            flank_multiplication_coefficient,
            flank_addition_coefficient,
        }
    }
}

impl GapAnalyzer for LaGapAnalyzer<'_> {
    fn fix_gap(&self, gap: &GapDescription) -> GapDescription {
        assert!(gap.no_trim(), "gap trims are unsupported");
        if gap == &GapDescription::default() {
            return GapDescription::default();
        }
        let distance = gap.estimated_dist();
        let inferred_overlap = if distance < 0 {
            distance.unsigned_abs() as usize
        } else {
            0
        };
        let flank = round(inferred_overlap as f64 * Self::ESTIMATED_GAP_MULTIPLIER) as usize
            + Self::GAP_ADDITIONAL_COEFFICIENT;
        let analyzer = SwOverlapAnalyzer::new(flank);
        let overlap = analyzer.analyze_edges(self.graph, gap.left(), gap.right());
        if overlap.size() < self.min_la_length {
            return GapDescription::default();
        }

        let left_trim = self.graph.edge_length(gap.left()) + self.k - overlap.r1.end_pos;
        let max_flank = overlap.r2.start_pos.max(left_trim);
        let flank_cost = round(max_flank as f64 * self.flank_multiplication_coefficient) as i32
            + self.flank_addition_coefficient;
        if flank_cost > overlap.size() as i32
            || ls(overlap.identity(), Self::IDENTITY_RATIO)
            || overlap.r1.end_pos <= self.k
            || overlap.r2.start_pos >= self.graph.edge_length(gap.right())
        {
            return GapDescription::default();
        }

        GapDescription::new(
            gap.left(),
            gap.right(),
            -(overlap.r2.size() as i32),
            left_trim,
            overlap.r2.start_pos,
        )
    }
}

pub struct CompositeGapAnalyzer<'a> {
    joiners: Vec<SharedGapAnalyzer<'a>>,
    may_overlap_threshold: usize,
    must_overlap_threshold: i32,
    artificial_gap: usize,
}

impl<'a> CompositeGapAnalyzer<'a> {
    pub fn new(
        _graph: &Graph,
        joiners: Vec<SharedGapAnalyzer<'a>>,
        may_overlap_threshold: usize,
        must_overlap_threshold: i32,
        artificial_gap: usize,
    ) -> Self {
        Self {
            joiners,
            may_overlap_threshold,
            must_overlap_threshold,
            artificial_gap,
        }
    }
}

impl GapAnalyzer for CompositeGapAnalyzer<'_> {
    fn fix_gap(&self, gap: &GapDescription) -> GapDescription {
        assert!(gap.no_trim(), "gap trims are unsupported");
        if gap.estimated_dist() > self.may_overlap_threshold as i32 {
            return gap.clone();
        }

        for joiner in &self.joiners {
            let fixed = joiner.fix_gap(gap);
            if fixed != GapDescription::default() {
                return fixed;
            }
        }
        if gap.estimated_dist() < self.must_overlap_threshold {
            return GapDescription::default();
        }

        let mut fixed = gap.clone();
        fixed.set_estimated_dist(gap.estimated_dist().max(self.artificial_gap as i32));
        fixed
    }
}
