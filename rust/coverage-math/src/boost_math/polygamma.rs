// From Boost.Math 1.84, special_functions/{digamma,trigamma}.hpp.
// Copyright John Maddock 2006.
// Distributed under the Boost Software License, Version 1.0.

use super::{evaluate_polynomial, evaluate_rational};
use std::f64::consts::PI;

/// Log-gamma derivative.
pub fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    if x <= -1.0 {
        x = 1.0 - x;
        let mut remainder = x - x.floor();
        if remainder > 0.5 {
            remainder -= 1.0;
        }
        if remainder == 0.0 {
            return f64::NAN;
        }
        result = PI / (PI * remainder).tan();
    }
    if x == 0.0 {
        return f64::NAN;
    }
    if x >= 10.0 {
        result += digamma_imp_large(x);
    } else {
        while x > 2.0 {
            x -= 1.0;
            result += 1.0 / x;
        }
        while x < 1.0 {
            result -= 1.0 / x;
            x += 1.0;
        }
        result += digamma_imp_1_2(x);
    }
    result
}

fn digamma_imp_large(x: f64) -> f64 {
    let x = x - 1.0;
    let mut result = x.ln();
    result += 1.0 / (2.0 * x);
    let z = 1.0 / (x * x);
    result -= z * evaluate_polynomial(&LARGE_P, z);
    result
}

fn digamma_imp_1_2(x: f64) -> f64 {
    const ROOT_1: f64 = 1569415565.0 / 1073741824.0;
    const ROOT_2: f64 = (381566830.0 / 1073741824.0) / 1073741824.0;
    const ROOT_3: f64 = 0.9016312093258695918615325266959189453125e-19;
    let g = ((x - ROOT_1) - ROOT_2) - ROOT_3;
    let r = evaluate_rational(&DIGAMMA_1_2_P, &DIGAMMA_1_2_Q, x - 1.0);
    g * f64::from(0.99558162689208984_f32) + g * r
}

/// Second log-gamma derivative.
pub fn trigamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    if x <= 0.0 {
        let z = 1.0 - x;
        if x.floor() == x {
            return f64::NAN;
        }
        let sine_arg = if x.abs() < z.abs() { x } else { z };
        let s = sin_pi(sine_arg);
        return -trigamma(z) + PI * PI / (s * s);
    }
    if x < 1.0 {
        result = 1.0 / (x * x);
        x += 1.0;
    }
    result += trigamma_prec(x);
    if result.is_infinite() && x.is_finite() {
        f64::NAN
    } else {
        result
    }
}

fn trigamma_prec(x: f64) -> f64 {
    if x <= 2.0 {
        (2.109325408935546875 + evaluate_rational(&TRIGAMMA_1_2_P, &TRIGAMMA_1_2_Q, x)) / (x * x)
    } else if x <= 4.0 {
        (1.0 + evaluate_rational(&TRIGAMMA_2_4_P, &TRIGAMMA_2_4_Q, 1.0 / x)) / x
    } else {
        (1.0 + evaluate_rational(&TRIGAMMA_4_INF_P, &TRIGAMMA_4_INF_Q, 1.0 / x)) / x
    }
}

// Argument reduction from boost/math/special_functions/sin_pi.hpp.
pub(super) fn sin_pi(x: f64) -> f64 {
    let abs = x.abs();
    let floor = abs.floor();
    let frac = abs - floor;
    let residue = frac.min(1.0 - frac);
    let sine = (PI * residue).sin();
    if (floor % 2.0 == 1.0) != x.is_sign_negative() {
        -sine
    } else {
        sine
    }
}

const LARGE_P: [f64; 8] = [
    0.083333333333333333333333333333333333333333333333333,
    -0.0083333333333333333333333333333333333333333333333333,
    0.003968253968253968253968253968253968253968253968254,
    -0.0041666666666666666666666666666666666666666666666667,
    0.0075757575757575757575757575757575757575757575757576,
    -0.021092796092796092796092796092796092796092796092796,
    0.083333333333333333333333333333333333333333333333333,
    -0.44325980392156862745098039215686274509803921568627,
];

const DIGAMMA_1_2_P: [f64; 6] = [
    0.25479851061131551,
    -0.32555031186804491,
    -0.65031853770896507,
    -0.28919126444774784,
    -0.045251321448739056,
    -0.0020713321167745952,
];

const DIGAMMA_1_2_Q: [f64; 7] = [
    1.0,
    2.0767117023730469,
    1.4606242909763515,
    0.43593529692665969,
    0.054151797245674225,
    0.0021284987017821144,
    -0.55789841321675513e-6,
];

const TRIGAMMA_1_2_P: [f64; 6] = [
    -1.1093280605946045,
    -3.8310674472619321,
    -3.3703848401898283,
    0.28080574467981213,
    1.6638069578676164,
    0.64468386819102836,
];

const TRIGAMMA_1_2_Q: [f64; 6] = [
    1.0,
    3.4535389668541151,
    4.5208926987851437,
    2.7012734178351534,
    0.64468798399785611,
    -0.20314516859987728e-6,
];

const TRIGAMMA_2_4_P: [f64; 6] = [
    -0.13803835004508849e-7,
    0.50000049158540261,
    1.6077979838469348,
    2.5645435828098254,
    2.0534873203680393,
    0.74566981111565923,
];

const TRIGAMMA_2_4_Q: [f64; 6] = [
    1.0,
    2.8822787662376169,
    4.1681660554090917,
    2.7853527819234466,
    0.74967671848044792,
    -0.00057069112416246805,
];

const TRIGAMMA_4_INF_P: [f64; 7] = [
    0.68947581948701249e-17,
    0.49999999999998975,
    1.0177274392923795,
    2.498208511343429,
    2.1921221359427595,
    1.5897035272532764,
    0.40154388356961734,
];

const TRIGAMMA_4_INF_Q: [f64; 7] = [
    1.0,
    1.7021215452463932,
    4.4290431747556469,
    2.9745631894384922,
    2.3013614809773616,
    0.28360399799075752,
    0.022892987908906897,
];
