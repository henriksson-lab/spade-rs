// Boost.Math 1.84 functions used by SPAdes.
// See each module for the upstream source and copyright.

mod beta;
mod erf;
mod gamma;
mod inverse;
mod polygamma;
mod roots;
mod zeta;

pub use beta::ibeta;
pub use gamma::{gamma_q, lgamma};
pub use inverse::{gamma_q_inva, ibeta_inva};
pub use polygamma::{digamma, trigamma};
pub use zeta::zeta;

/// Boost.Math skew-normal PDF, including the native wrapper's NaN on
/// domain errors. From boost/math/distributions/{skew_normal,normal}.hpp.
///
/// Copyright Benjamin Sobotta 2012, John Maddock 2006-2007,
// and Paul A. Bristow 2006-2007.
/// Distributed under the Boost Software License, Version 1.0.
pub fn skew_normal_pdf(value: f64, location: f64, scale: f64, shape: f64) -> f64 {
    if !location.is_finite() || !(scale > 0.0 && scale.is_finite()) || !shape.is_finite() {
        return f64::NAN;
    }
    if value.is_infinite() {
        return 0.0;
    }
    let transformed = (value - location) / scale;
    let density = ((-transformed * transformed) / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt();
    let probability = erf::erf_imp(-(shape * transformed) / std::f64::consts::SQRT_2, true) / 2.0;
    density * probability * 2.0 / scale
}

fn evaluate_polynomial(coefficients: &[f64], x: f64) -> f64 {
    let (&last, rest) = coefficients.split_last().expect("polynomial coefficients");
    rest.iter().rev().fold(last, |value, &c| value * x + c)
}

fn evaluate_rational(p: &[f64], q: &[f64], x: f64) -> f64 {
    evaluate_polynomial(p, x) / evaluate_polynomial(q, x)
}
