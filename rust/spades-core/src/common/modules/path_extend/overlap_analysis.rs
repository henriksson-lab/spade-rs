// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::{CString, c_char, c_int};
use std::fmt;

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::bidirectional_path::PathGraph;
use crate::common::sequence::range::Range;
use crate::common::sequence::sequence::Sequence;

#[repr(C)]
#[derive(Default)]
struct AlignmentResult {
    query_begin: i32,
    query_end: i32,
    ref_begin: i32,
    ref_end: i32,
    matches: usize,
}

unsafe extern "C" {
    fn spades_ssw_overlap(
        query: *const c_char,
        reference: *const c_char,
        reference_length: c_int,
        result: *mut AlignmentResult,
    ) -> bool;
}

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
        let Ok(reference_length) = c_int::try_from(second.size()) else {
            return OverlapInfo::default();
        };
        let query = CString::new(first.str()).expect("packed query has no null base");
        let reference = second.str();
        let mut result = AlignmentResult::default();
        // SAFETY: The query is NUL-terminated, the reference contains the
        // supplied number of bases, and the result is a live C-layout value.
        let aligned = unsafe {
            spades_ssw_overlap(
                query.as_ptr(),
                reference.as_ptr().cast(),
                reference_length,
                &mut result,
            )
        };
        if !aligned {
            return OverlapInfo::default();
        }
        if result.query_begin < 0
            || result.query_end < result.query_begin
            || result.query_end as usize >= first.size()
            || result.ref_begin < 0
            || result.ref_end < result.ref_begin
            || result.ref_end as usize >= second.size()
        {
            return OverlapInfo::default();
        }
        OverlapInfo::new(
            Range::new(result.query_begin as usize, result.query_end as usize + 1),
            Range::new(result.ref_begin as usize, result.ref_end as usize + 1),
            result.matches,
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
