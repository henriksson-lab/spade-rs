// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::bidirectional_path::PathGraph;
use crate::common::sequence::range::Range;
use crate::common::sequence::sequence::Sequence;

use crate::common::alignment::striped_smith_waterman::{Aligner, Alignment};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OverlapInfo {
    pub r1: Range,
    pub r2: Range,
    pub match_cnt: usize,
}

impl OverlapInfo {
    pub fn new(r1: Range, r2: Range, match_cnt: usize) -> Self {
        assert!(match_cnt <= r1.size().min(r2.size()));
        Self { r1, r2, match_cnt }
    }

    pub fn identity(&self) -> f64 {
        if self.match_cnt == 0 {
            0.0
        } else {
            self.match_cnt as f64 / self.size() as f64
        }
    }

    pub fn size(&self) -> usize {
        self.r1.size().max(self.r2.size())
    }
}

impl fmt::Display for OverlapInfo {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "R1: [{}, {}]; R2: [{}, {}]; match_cnt: {}",
            self.r1.start_pos, self.r1.end_pos, self.r2.start_pos, self.r2.end_pos, self.match_cnt,
        )
    }
}

pub struct SwOverlapAnalyzer {
    flank_length: usize,
}

impl SwOverlapAnalyzer {
    pub fn new(flank_length: usize) -> Self {
        Self { flank_length }
    }

    fn inner_analyze(first: &Sequence, second: &Sequence) -> OverlapInfo {
        if first.empty() || second.empty() || first.size() > i32::MAX as usize {
            return OverlapInfo::default();
        }
        let reference = second.str();
        let Ok(aligner) = Aligner::new(reference.as_bytes(), 1, 3, 4, 3) else {
            return OverlapInfo::default();
        };
        let mut result = Alignment::default();
        if aligner.align(first.str().as_bytes(), &mut result).is_err() || result.score() == 0 {
            return OverlapInfo::default();
        }
        let Some((query_begin, query_end, ref_begin, ref_end)) = result.positions() else {
            return OverlapInfo::default();
        };
        if query_end < query_begin
            || query_end >= first.size()
            || ref_end < ref_begin
            || ref_end >= second.size()
        {
            return OverlapInfo::default();
        }
        let matches = result
            .cigar()
            .iter()
            .filter(|&&entry| entry & 15 == 7)
            .map(|&entry| (entry >> 4) as usize)
            .sum();
        OverlapInfo::new(
            Range::new(query_begin, query_end + 1),
            Range::new(ref_begin, ref_end + 1),
            matches,
        )
    }

    pub fn analyze_overlap(&self, first: &Sequence, second: &Sequence) -> OverlapInfo {
        let start = first.size().saturating_sub(self.flank_length);
        let end = second.size().min(self.flank_length);
        let mut result = Self::inner_analyze(&first.subseq_from(start), &second.subseq(0, end));
        if result != OverlapInfo::default() {
            result.r1.start_pos += start;
            result.r1.end_pos += start;
        }
        result
    }

    pub fn analyze_edges(&self, graph: &PathGraph, first: EdgeId, second: EdgeId) -> OverlapInfo {
        self.analyze_overlap(
            graph.edge_data(first).nucls(),
            graph.edge_data(second).nucls(),
        )
    }
}
