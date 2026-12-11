// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::math::xmath::gr;

pub fn pair_info_path_length_upper_bound(k: usize, insert_size: usize, delta: f64) -> usize {
    let length = insert_size as f64 + delta - k as f64 - 2.0;
    assert!(
        gr(length, 0.0),
        "paired-info path length upper bound is not positive"
    );
    length.floor() as usize
}

pub fn pair_info_path_length_lower_bound(
    k: usize,
    first_length: usize,
    second_length: usize,
    gap: i32,
    delta: f64,
) -> usize {
    let length =
        f64::from(gap) + k as f64 + 2.0 - first_length as f64 - second_length as f64 - delta;
    if gr(length, 0.0) {
        length.floor() as usize
    } else {
        0
    }
}
