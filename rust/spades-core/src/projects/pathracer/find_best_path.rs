// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashSet;

use super::{fees::Fees, string_cursor::StringCursor};

pub use super::hmmpath::find_best_path;

pub fn score_sequence(fees: &Fees, sequence: &[u8]) -> f64 {
    let Some(last) = sequence.len().checked_sub(1) else {
        return find_best_path::<StringCursor>(fees, &[], sequence).best_score();
    };
    let start = StringCursor::new(0);
    let finish = StringCursor::new(last);
    let paths = find_best_path(fees, &[start], sequence);
    paths
        .pathlink_mutable()
        .set_finishes(&HashSet::from([finish]));
    paths.best_score()
}

pub fn score_subsequence(fees: &Fees, sequence: &[u8]) -> f64 {
    let initial: Vec<_> = (0..sequence.len()).map(StringCursor::new).collect();
    find_best_path(fees, &initial, sequence).best_score()
}
