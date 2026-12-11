// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::h_seq::HomopolymerRun;

pub type ScoreMatrix = [[f64; 64]; 4];

pub fn consensus(scores: &ScoreMatrix) -> (HomopolymerRun, f64) {
    let mut max = f64::NEG_INFINITY;
    let mut run = HomopolymerRun::new(0, 1);
    for (nucleotide, row) in scores.iter().enumerate() {
        for (len, &score) in row.iter().enumerate().skip(1) {
            if score > max {
                max = score;
                run = HomopolymerRun::new(nucleotide as u8, len as u8);
            }
        }
    }
    (run, max)
}
