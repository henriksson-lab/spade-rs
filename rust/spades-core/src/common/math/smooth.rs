// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

/// Arithmetic used in the extrapolated endpoints of the running median.
pub trait SmoothValue: Copy + PartialOrd {
    fn extrapolate(left: Self, right: Self) -> Self;
}

macro_rules! impl_smooth_integer {
    ($($type:ty),+ $(,)?) => {
        $(impl SmoothValue for $type {
            fn extrapolate(left: Self, right: Self) -> Self {
                left.wrapping_mul(3).wrapping_sub(right.wrapping_mul(2))
            }
        })+
    };
}

impl_smooth_integer!(u32, u64, u128, usize, i32, i64, i128, isize);

impl SmoothValue for f32 {
    fn extrapolate(left: Self, right: Self) -> Self {
        3.0 * left - 2.0 * right
    }
}

impl SmoothValue for f64 {
    fn extrapolate(left: Self, right: Self) -> Self {
        3.0 * left - 2.0 * right
    }
}

fn median_of_3<T: PartialOrd>(u: T, v: T, w: T) -> T {
    if (u <= v && v <= w) || (u >= v && v >= w) {
        return v;
    }
    if (u <= w && w <= v) || (u >= w && w >= v) {
        return w;
    }
    u
}

fn index_of_median_of_3<T: PartialOrd>(u: T, v: T, w: T) -> isize {
    if (u <= v && v <= w) || (u >= v && v >= w) {
        return 0;
    }
    if (u <= w && w <= v) || (u >= w && w >= v) {
        return 1;
    }
    -1
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SmoothEndRule {
    No,
    Copy,
    #[default]
    Tukey,
}

fn smooth_end_step<T: SmoothValue>(x: &[T], y: &mut [T], end_rule: SmoothEndRule) -> bool {
    let n = x.len();
    match end_rule {
        SmoothEndRule::No => false,
        SmoothEndRule::Copy => {
            y[0] = x[0];
            y[n - 1] = x[n - 1];
            false
        }
        SmoothEndRule::Tukey => {
            y[0] = median_of_3(T::extrapolate(y[1], y[2]), x[0], y[1]);
            let changed = y[0] != x[0];
            y[n - 1] = median_of_3(y[n - 2], x[n - 1], T::extrapolate(y[n - 2], y[n - 3]));
            changed || y[n - 1] != x[n - 1]
        }
    }
}

fn smooth_3<T: SmoothValue>(x: &[T], y: &mut [T], end_rule: SmoothEndRule) -> bool {
    let mut changed = false;
    for (i, window) in x.windows(3).enumerate() {
        let offset = index_of_median_of_3(window[0], window[1], window[2]);
        y[i + 1] = window[(1 + offset) as usize];
        changed |= offset != 0;
    }
    changed | smooth_end_step(x, y, end_rule)
}

fn smooth_3r<T: SmoothValue>(x: &[T], y: &mut [T], z: &mut [T], end_rule: SmoothEndRule) -> usize {
    let n = x.len();
    let mut changed = smooth_3(x, y, SmoothEndRule::Copy);
    let mut iterations = usize::from(changed);
    while changed {
        changed = smooth_3(y, z, SmoothEndRule::No);
        if changed {
            iterations += 1;
            y[1..n - 1].copy_from_slice(&z[1..n - 1]);
        }
    }
    changed |= smooth_end_step(x, y, end_rule);
    if iterations > 0 {
        iterations
    } else {
        usize::from(changed)
    }
}

fn split_test<T: PartialOrd>(x: &[T], i: usize) -> bool {
    if x[i] != x[i + 1] {
        return false;
    }
    if (x[i - 1] <= x[i] && x[i + 1] <= x[i + 2]) || (x[i - 1] >= x[i] && x[i + 1] >= x[i + 2]) {
        return false;
    }
    true
}

fn smooth_split_3<T: SmoothValue>(x: &[T], y: &mut [T], do_ends: bool) -> bool {
    let n = x.len();
    let mut changed = false;
    y.copy_from_slice(x);

    if do_ends && split_test(x, 1) {
        changed = true;
        y[1] = x[0];
        y[2] = median_of_3(x[2], x[3], T::extrapolate(x[3], x[4]));
    }

    for i in 2..n.saturating_sub(3) {
        if split_test(x, i) {
            let left = T::extrapolate(x[i - 1], x[i - 2]);
            let offset = index_of_median_of_3(x[i], x[i - 1], left);
            if offset > -1 {
                y[i] = if offset == 0 { x[i - 1] } else { left };
                changed = y[i] != x[i];
            }

            let right = T::extrapolate(x[i + 2], x[i + 3]);
            let offset = index_of_median_of_3(x[i + 1], x[i + 2], right);
            if offset > -1 {
                y[i + 1] = if offset == 0 { x[i + 2] } else { right };
                changed = y[i + 1] != x[i + 1];
            }
        }
    }

    if do_ends && split_test(x, n - 3) {
        changed = true;
        y[n - 2] = x[n - 1];
        y[n - 3] = median_of_3(x[n - 3], x[n - 4], T::extrapolate(x[n - 4], x[n - 5]));
    }
    changed
}

/// Applies the 3R, split, and 3R stages in order.
///
/// Matches C++ `math::Smooth3RS3R`.
/// The input must be nonempty, with at least three values for Tukey ends
/// or five values when splitting ends. The upstream defaults are Tukey
/// ends and `split_ends = false`.
pub fn smooth_3rs3r<T>(y: &mut Vec<T>, x: &[T], end_rule: SmoothEndRule, split_ends: bool) -> usize
where
    T: SmoothValue + Default,
{
    let n = x.len();
    assert!(n > 0);
    assert!(end_rule != SmoothEndRule::Tukey || n >= 3);
    assert!(!split_ends || n >= 5);
    y.resize(n, T::default());
    let mut z = vec![T::default(); n];
    let mut w = vec![T::default(); n];

    let mut iterations = smooth_3r(x, y, &mut z, end_rule);
    let changed = smooth_split_3(y, &mut z, split_ends);
    if changed {
        iterations += smooth_3r(&z, y, &mut w, end_rule);
    }
    iterations + usize::from(changed)
}
