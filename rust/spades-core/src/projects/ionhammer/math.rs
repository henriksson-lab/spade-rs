// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

unsafe extern "C" {
    safe fn spades_ionhammer_lgamma(x: f64) -> f64;
    safe fn spades_ionhammer_digamma(x: f64) -> f64;
    safe fn spades_ionhammer_trigamma(x: f64) -> f64;
    safe fn spades_ionhammer_gamma_q(a: f64, x: f64) -> f64;
    safe fn spades_ionhammer_gamma_q_inva(x: f64, q: f64) -> f64;
    safe fn spades_ionhammer_ibeta(a: f64, b: f64, x: f64) -> f64;
    safe fn spades_ionhammer_ibeta_inva(b: f64, x: f64, p: f64) -> f64;
}

// Each wrapper accepts only scalar values. C++ catches domain and evaluation
// exceptions at the boundary and returns NaN.
pub fn lgamma(x: f64) -> f64 {
    spades_ionhammer_lgamma(x)
}

pub fn digamma(x: f64) -> f64 {
    spades_ionhammer_digamma(x)
}

pub fn trigamma(x: f64) -> f64 {
    spades_ionhammer_trigamma(x)
}

pub fn gamma_q(a: f64, x: f64) -> f64 {
    spades_ionhammer_gamma_q(a, x)
}

pub fn gamma_q_inva(x: f64, q: f64) -> f64 {
    spades_ionhammer_gamma_q_inva(x, q)
}

pub fn ibeta(a: f64, b: f64, x: f64) -> f64 {
    spades_ionhammer_ibeta(a, b, x)
}

pub fn ibeta_inva(b: f64, x: f64, p: f64) -> f64 {
    spades_ionhammer_ibeta_inva(b, x, p)
}
