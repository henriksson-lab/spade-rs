// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::h_seq::HSeq;

pub const K: usize = 16;
pub type HKmer = HSeq<K>;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HKmerDistanceResult {
    pub hamming: f64,
    pub levenshtein: f64,
}

impl HKmerDistanceResult {
    pub fn new(hamming: f64, levenshtein: f64) -> Self {
        Self {
            hamming,
            levenshtein,
        }
    }
}

pub fn hkmer_distance(left: &HKmer, right: &HKmer) -> HKmerDistanceResult {
    let mut result = HKmerDistanceResult::default();
    for (&first, &second) in left.iter().zip(right.iter()) {
        if first.nucl() != second.nucl() {
            return HKmerDistanceResult::new(f64::INFINITY, f64::INFINITY);
        }
        if first.len() != second.len() {
            result.hamming += 1.0;
            result.levenshtein += f64::from(first.len().abs_diff(second.len()));
        }
    }
    result
}
