// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

/// Returns the high 64 bits of the product of two 64-bit integers.
pub const fn multiply_high_u64(x: u64, y: u64) -> u64 {
    ((x as u128 * y as u128) >> 64) as u64
}
