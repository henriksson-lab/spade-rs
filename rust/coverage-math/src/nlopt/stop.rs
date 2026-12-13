// Copyright (c) 2007-2012 Massachusetts Institute of Technology
// See LICENSE-NLopt for details.

fn relstop(vold: f64, vnew: f64, reltol: f64, abstol: f64) -> bool {
    if vold.is_infinite() {
        return false;
    }
    let delta = (vnew - vold).abs();
    delta < abstol
        || delta < reltol * (vnew.abs() + vold.abs()) * 0.5
        || (reltol > 0.0 && vnew == vold)
}

pub(super) fn nlopt_stop_ftol(ftol_rel: f64, ftol_abs: f64, f: f64, oldf: f64) -> bool {
    relstop(oldf, f, ftol_rel, ftol_abs)
}

pub(super) fn nlopt_stop_x<const N: usize>(
    xtol_rel: f64,
    xtol_abs: &[f64; N],
    x: &[f64; N],
    oldx: &[f64; N],
) -> bool {
    (0..N).all(|i| relstop(oldx[i], x[i], xtol_rel, xtol_abs[i]))
}

pub(super) fn nlopt_stop_evals(maxeval: usize, nevals: usize) -> bool {
    maxeval > 0 && nevals >= maxeval
}
