// Copyright (c) 2007-2012 Massachusetts Institute of Technology
// See LICENSE-NLopt for details.

/// Initial step selection from nlopt/api/options.c.
pub(super) fn nlopt_set_default_initial_step<const N: usize>(
    x: &[f64; N],
    lb: &[f64; N],
    ub: &[f64; N],
) -> [f64; N] {
    std::array::from_fn(|i| {
        let mut step = f64::INFINITY;
        if ub[i].is_finite() && lb[i].is_finite() && ub[i] > lb[i] {
            step = (ub[i] - lb[i]) * 0.25;
        }
        if ub[i].is_finite() && ub[i] - x[i] < step && ub[i] > x[i] {
            step = (ub[i] - x[i]) * 0.75;
        }
        if lb[i].is_finite() && x[i] - lb[i] < step && x[i] > lb[i] {
            step = (x[i] - lb[i]) * 0.75;
        }
        if step.is_infinite() {
            if ub[i].is_finite() && (ub[i] - x[i]).abs() < step.abs() {
                step = (ub[i] - x[i]) * 1.1;
            }
            if lb[i].is_finite() && (x[i] - lb[i]).abs() < step.abs() {
                step = (x[i] - lb[i]) * 1.1;
            }
        }
        if step.is_infinite() || step == 0.0 {
            step = x[i];
        }
        if step.is_infinite() || step == 0.0 {
            step = 1.0;
        }
        step
    })
}
