// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

/// Integer logarithm, with `0` and `1` as the terminating cases.
///
/// Matches C++ `log_<N, base>::value`.
pub const fn log(n: usize, base: usize) -> usize {
    if n <= 1 {
        return 0;
    }
    assert!(base >= 2);
    1 + log(n / base, base)
}
