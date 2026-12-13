// From Boost.Math 1.84, special_functions/erf.hpp, erf_imp (53-bit).
// Copyright John Maddock 2006.
// Distributed under the Boost Software License, Version 1.0.

use super::evaluate_rational;

pub(super) fn erf_imp(z: f64, invert: bool) -> f64 {
    if z.is_nan() {
        return f64::NAN;
    }
    if z < 0.0 {
        return if !invert {
            -erf_imp(-z, false)
        } else if z < -0.5 {
            2.0 - erf_imp(-z, true)
        } else {
            1.0 + erf_imp(-z, false)
        };
    }

    let (result, invert) = if z < 0.5 {
        let value = if z == 0.0 {
            0.0
        } else if z < 1e-10 {
            z * 1.125 + z * 0.003379167095512573896158903121545171688
        } else {
            z * (1.044948577880859375 + evaluate_rational(&SMALL_P, &SMALL_Q, z * z))
        };
        (value, invert)
    } else if z < if invert { 28.0 } else { f64::from(5.93_f32) } {
        let value = if z < 1.5 {
            (0.405935764312744140625
                + evaluate_rational(&TO_ONE_AND_HALF_P, &TO_ONE_AND_HALF_Q, z - 0.5))
                * ((-z * z).exp() / z)
        } else {
            let rational = if z < 2.5 {
                0.50672817230224609375
                    + evaluate_rational(&TO_TWO_AND_HALF_P, &TO_TWO_AND_HALF_Q, z - 1.5)
            } else if z < 4.5 {
                0.5405750274658203125
                    + evaluate_rational(&TO_FOUR_AND_HALF_P, &TO_FOUR_AND_HALF_Q, z - 3.5)
            } else {
                0.5579090118408203125 + evaluate_rational(&TAIL_P, &TAIL_Q, 1.0 / z)
            };

            // Boost truncates the frexp significand to 26 significant bits.
            // z is a positive normal f64 in this branch.
            let hi = f64::from_bits(z.to_bits() & !((1 << 27) - 1));
            let lo = z - hi;
            let sq = z * z;
            let err_sqr = ((hi * hi - sq) + 2.0 * hi * lo) + lo * lo;
            rational * ((-sq).exp() * (-err_sqr).exp() / z)
        };
        (value, !invert)
    } else {
        (0.0, !invert)
    };
    if invert { 1.0 - result } else { result }
}

const SMALL_P: [f64; 5] = [
    0.0834305892146531832907,
    -0.338165134459360935041,
    -0.0509990735146777432841,
    -0.00772758345802133288487,
    -0.000322780120964605683831,
];

const SMALL_Q: [f64; 5] = [
    1.0,
    0.455004033050794024546,
    0.0875222600142252549554,
    0.00858571925074406212772,
    0.000370900071787748000569,
];

const TO_ONE_AND_HALF_P: [f64; 6] = [
    -0.098090592216281240205,
    0.178114665841120341155,
    0.191003695796775433986,
    0.0888900368967884466578,
    0.0195049001251218801359,
    0.00180424538297014223957,
];

const TO_ONE_AND_HALF_Q: [f64; 7] = [
    1.0,
    1.84759070983002217845,
    1.42628004845511324508,
    0.578052804889902404909,
    0.12385097467900864233,
    0.0113385233577001411017,
    0.337511472483094676155e-5,
];

const TO_TWO_AND_HALF_P: [f64; 6] = [
    -0.0243500476207698441272,
    0.0386540375035707201728,
    0.04394818964209516296,
    0.0175679436311802092299,
    0.00323962406290842133584,
    0.000235839115596880717416,
];

const TO_TWO_AND_HALF_Q: [f64; 6] = [
    1.0,
    1.53991494948552447182,
    0.982403709157920235114,
    0.325732924782444448493,
    0.0563921837420478160373,
    0.00410369723978904575884,
];

const TO_FOUR_AND_HALF_P: [f64; 6] = [
    0.00295276716530971662634,
    0.0137384425896355332126,
    0.00840807615555585383007,
    0.00212825620914618649141,
    0.000250269961544794627958,
    0.113212406648847561139e-4,
];

const TO_FOUR_AND_HALF_Q: [f64; 6] = [
    1.0,
    1.04217814166938418171,
    0.442597659481563127003,
    0.0958492726301061423444,
    0.0105982906484876531489,
    0.000479411269521714493907,
];

const TAIL_P: [f64; 7] = [
    0.00628057170626964891937,
    0.0175389834052493308818,
    -0.212652252872804219852,
    -0.687717681153649930619,
    -2.5518551727311523996,
    -3.22729451764143718517,
    -2.8175401114513378771,
];

const TAIL_Q: [f64; 7] = [
    1.0,
    2.79257750980575282228,
    11.0567237927800161565,
    15.930646027911794143,
    22.9367376522880577224,
    13.5064170191802889145,
    5.48409182238641741584,
];
