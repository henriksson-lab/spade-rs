// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use crate::include::k_range::{MAX_K, MIN_K};

pub type SeqElementType = u64;

pub const fn t_size() -> usize {
    size_of::<SeqElementType>()
}

pub const fn get_t_elements_number(value: usize) -> usize {
    value.wrapping_sub(1) / (t_size() << 2) + 1
}

pub const fn get_k_by_ts(value: usize) -> usize {
    value.wrapping_mul(t_size() << 2)
}

pub const fn get_upper_bound(value: usize) -> usize {
    get_k_by_ts(get_t_elements_number(value))
}

pub const UPPER_BOUND: usize = get_upper_bound(MAX_K);
pub const MAX_TS: usize = get_t_elements_number(MAX_K);
pub const MIN_TS: usize = get_t_elements_number(MIN_K);
pub const SEQ_SIZE: usize = MAX_TS * t_size();
