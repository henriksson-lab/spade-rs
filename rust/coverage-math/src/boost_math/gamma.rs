// From Boost.Math 1.84, special_functions/gamma.hpp, lanczos.hpp,
// detail/lgamma_small.hpp and detail/igamma_large.hpp.
// Copyright John Maddock 2006-2007, 2013-2020, Paul A. Bristow 2007,
// 2013-2014, Nikhar Agrawal 2013-2014, and Christopher Kormanyos
// 2013-2014, 2020.
// Distributed under the Boost Software License, Version 1.0.

use super::{erf::erf_imp, evaluate_polynomial, evaluate_rational, polygamma::sin_pi};
use std::f64::consts::{E, PI};

const EULER: f64 = 0.5772156649015328606065120900824;
pub(super) const LANCZOS_G: f64 = 6.024680040776729583740234375;
pub(super) const MAX_SERIES_ITERATIONS: usize = 1_000_000;
pub(super) const LOG_MIN: f64 = -708.3964185322641;
pub(super) const LOG_MAX: f64 = 709.782712893384;

pub fn lgamma(z: f64) -> f64 {
    let root_epsilon = f64::EPSILON.sqrt();
    if z <= -root_epsilon {
        if z.floor() == z {
            return f64::NAN;
        }
        let t = (z * sin_pi(z)).abs();
        return PI.ln() - lgamma(-z) - t.ln();
    }
    if z < root_epsilon {
        if z == 0.0 {
            return f64::NAN;
        }
        return if 4.0 * z.abs() < f64::EPSILON {
            -z.abs().ln()
        } else {
            (1.0 / z - EULER).abs().ln()
        };
    }
    let result = if z < 15.0 {
        lgamma_small_imp(z, z - 1.0, z - 2.0)
    } else if z < 100.0 {
        gamma_imp(z).ln()
    } else {
        let zgh = z + LANCZOS_G - 0.5;
        let mut result = (zgh.ln() - 1.0) * (z - 0.5);
        if result * f64::EPSILON < 20.0 {
            result += lanczos_sum_exp_g_scaled(z).ln();
        }
        result
    };
    if result.is_infinite() && z.is_finite() {
        f64::NAN
    } else {
        result
    }
}

fn lgamma_small_imp(mut z: f64, mut zm1: f64, mut zm2: f64) -> f64 {
    let mut result = 0.0;
    if z < f64::EPSILON {
        result = -z.ln();
    } else if zm1 == 0.0 || zm2 == 0.0 {
        // Both Gamma(1) and Gamma(2) are one.
    } else if z > 2.0 {
        if z >= 3.0 {
            while z >= 3.0 {
                z -= 1.0;
                result += z.ln();
            }
            zm2 = z - 2.0;
        }
        let r = zm2 * (z + 1.0);
        result += r * 0.158963680267333984375
            + r * evaluate_rational(&LGAMMA_TO_THREE_P, &LGAMMA_TO_THREE_Q, zm2);
    } else {
        if z < 1.0 {
            result -= z.ln();
            zm2 = zm1;
            zm1 = z;
            z += 1.0;
        }
        let prefix = zm1 * zm2;
        if z <= 1.5 {
            result += prefix * 0.52815341949462890625
                + prefix
                    * evaluate_rational(&LGAMMA_TO_ONE_AND_HALF_P, &LGAMMA_TO_ONE_AND_HALF_Q, zm1);
        } else {
            result += prefix * 0.452017307281494140625
                + prefix * evaluate_rational(&LGAMMA_TO_TWO_P, &LGAMMA_TO_TWO_Q, -zm2);
        }
    }
    result
}

fn gamma_imp(z: f64) -> f64 {
    if z > 0.0 && z.floor() == z && z < 171.0 {
        return (1..z as u32).fold(1.0, |f, n| f * f64::from(n));
    }
    if z < f64::EPSILON.sqrt() {
        return 1.0 / z - EULER;
    }
    let sum = lanczos_rational(&LANCZOS_P, z);
    let zgh = z + LANCZOS_G - 0.5;
    if z * zgh.ln() > LOG_MAX {
        let hp = zgh.powf(z / 2.0 - 0.25);
        sum * (hp / zgh.exp()) * hp
    } else {
        sum * (zgh.powf(z - 0.5) / zgh.exp())
    }
}

fn lanczos_rational(numerator: &[f64; 13], z: f64) -> f64 {
    if z <= 1.0 {
        evaluate_rational(numerator, &LANCZOS_Q, z)
    } else {
        let mut p = numerator[0];
        let mut q = LANCZOS_Q[0];
        let inv = 1.0 / z;
        for (&pc, &qc) in numerator[1..].iter().zip(&LANCZOS_Q[1..]) {
            p = p * inv + pc;
            q = q * inv + qc;
        }
        p / q
    }
}

pub(super) fn lanczos_sum_exp_g_scaled(z: f64) -> f64 {
    lanczos_rational(&LANCZOS_EXP_SCALED_P, z)
}

// Only the large positive z, small positive delta branch is used by BGRAT.
pub(super) fn tgamma_delta_ratio_imp_lanczos(z: f64, delta: f64) -> f64 {
    let zgh = z + LANCZOS_G - 0.5;
    let result = if z + delta == z {
        (-delta).exp()
    } else {
        ((0.5 - z) * (delta / zgh).ln_1p()).exp()
            * (lanczos_rational(&LANCZOS_P, z) / lanczos_rational(&LANCZOS_P, z + delta))
    };
    result * (E / (zgh + delta)).powf(delta)
}

fn log1pmx(x: f64) -> f64 {
    if x.abs() >= 0.1 {
        return x.ln_1p() - x;
    }
    let mut term = -x * x;
    let mut sum = term / 2.0;
    for n in 3..=128 {
        term *= -x;
        let addend = term / f64::from(n);
        sum += addend;
        if addend.abs() <= sum.abs() * f64::EPSILON {
            break;
        }
    }
    sum
}

pub(super) fn regularised_gamma_prefix(a: f64, z: f64) -> f64 {
    if z >= f64::MAX {
        return 0.0;
    }
    if a < 1.0 {
        return if a < 1.0 / f64::MAX {
            (a * z.ln() - z - lgamma(a)).exp()
        } else {
            z.powf(a) * (-z).exp() / gamma_imp(a)
        };
    }
    let agh = a + LANCZOS_G - 0.5;
    let d = ((z - a) - LANCZOS_G + 0.5) / agh;
    let prefix = if (d * d * a).abs() <= 100.0 && a > 150.0 {
        (a * log1pmx(d) + z * (0.5 - LANCZOS_G) / agh).exp()
    } else {
        let alz = a * (z / agh).ln();
        let amz = a - z;
        if alz.min(amz) <= LOG_MIN || alz.max(amz) >= LOG_MAX {
            if alz.min(amz) / 2.0 > LOG_MIN && alz.max(amz) / 2.0 < LOG_MAX {
                let root = (z / agh).powf(a / 2.0) * (amz / 2.0).exp();
                root * root
            } else if z > a && alz.min(amz) / 4.0 > LOG_MIN && alz.max(amz) / 4.0 < LOG_MAX {
                let root = (z / agh).powf(a / 4.0) * (amz / 4.0).exp();
                let square = root * root;
                square * square
            } else if amz / a > LOG_MIN && amz / a < LOG_MAX {
                (z * (amz / a).exp() / agh).powf(a)
            } else {
                (alz + amz).exp()
            }
        } else {
            (z / agh).powf(a) * amz.exp()
        }
    };
    prefix * ((agh / E).sqrt() / lanczos_sum_exp_g_scaled(a))
}

fn finite_gamma_q(a: f64, x: f64) -> f64 {
    let mut term = (-x).exp();
    let mut sum = term;
    for n in 1..a as u32 {
        term /= f64::from(n);
        term *= x;
        sum += term;
    }
    sum
}

fn finite_half_gamma_q(a: f64, x: f64) -> f64 {
    let mut result = erf_imp(x.sqrt(), true);
    if result != 0.0 && a > 1.0 {
        let mut term = (-x).exp() / (PI * x).sqrt();
        term *= x;
        term /= 0.5;
        let mut sum = term;
        for n in 2..a.ceil() as u32 {
            term /= f64::from(n) - 0.5;
            term *= x;
            sum += term;
        }
        result += sum;
    }
    result
}

fn lower_gamma_series(a: f64, x: f64, mut sum: f64) -> f64 {
    let mut term = 1.0;
    for n in 1..=MAX_SERIES_ITERATIONS {
        sum += term;
        if term.abs() <= sum.abs() * f64::EPSILON {
            return sum;
        }
        term *= x / (a + n as f64);
    }
    f64::NAN
}

fn upper_gamma_fraction(a: f64, x: f64) -> f64 {
    // Modified Lentz method, as in Boost.Math continued_fraction_a.
    let tiny = f64::MIN_POSITIVE;
    let init = x - a + 1.0;
    let first_z = init + 2.0;
    let mut f = if first_z == 0.0 { tiny } else { first_z };
    let mut c = f;
    let mut d: f64 = 0.0;
    let mut z = first_z;
    for k in 2..=MAX_SERIES_ITERATIONS {
        z += 2.0;
        let k = k as f64;
        let numerator = k * (a - k);
        d = z + numerator * d;
        if d == 0.0 {
            d = tiny;
        }
        c = z + numerator / c;
        if c == 0.0 {
            c = tiny;
        }
        d = 1.0 / d;
        let ratio = c * d;
        f *= ratio;
        if (ratio - 1.0).abs() <= f64::EPSILON {
            return 1.0 / (init + (a - 1.0) / f);
        }
    }
    f64::NAN
}

fn tgamma_small_upper_part(a: f64, x: f64) -> f64 {
    let tg1pm1 = lgamma_small_imp(1.0 + a, a, a - 1.0).exp_m1();
    let gamma = (tg1pm1 + 1.0) / a;
    let powm1 = (a * x.ln()).exp_m1();
    let result = (tg1pm1 - powm1) / a;
    let power = powm1 + 1.0;
    let mut sum = -result / power;
    let mut term = -x;
    let mut apn = a + 1.0;
    for n in 2..MAX_SERIES_ITERATIONS {
        let addend = term / apn;
        sum += addend;
        if addend.abs() <= sum.abs() * f64::EPSILON {
            return -power * sum / gamma;
        }
        term *= -x;
        term /= n as f64;
        apn += 1.0;
    }
    f64::NAN
}

fn incomplete_tgamma_large_x(a: f64, x: f64) -> f64 {
    let mut a_poch = a - 1.0;
    let mut term: f64 = 1.0;
    let mut sum: f64 = 0.0;
    for _ in 0..MAX_SERIES_ITERATIONS {
        sum += term;
        if !sum.is_finite() {
            return f64::NAN;
        }
        if term.abs() <= sum.abs() * f64::EPSILON {
            return sum;
        }
        term *= a_poch / x;
        a_poch -= 1.0;
    }
    f64::NAN
}

fn igamma_temme_large(a: f64, x: f64) -> f64 {
    let sigma = (x - a) / a;
    let phi = -log1pmx(sigma);
    let y = a * phi;
    let z = (2.0 * phi).sqrt().copysign(x - a);
    let workspace = [
        evaluate_polynomial(&TEMME_C0, z),
        evaluate_polynomial(&TEMME_C1, z),
        evaluate_polynomial(&TEMME_C2, z),
        evaluate_polynomial(&TEMME_C3, z),
        evaluate_polynomial(&TEMME_C4, z),
        evaluate_polynomial(&TEMME_C5, z),
        evaluate_polynomial(&TEMME_C6, z),
        evaluate_polynomial(&TEMME_C7, z),
        evaluate_polynomial(&TEMME_C8, z),
        -0.00059676129019274625,
    ];
    let mut result = evaluate_polynomial(&workspace, 1.0 / a);
    result *= (-y).exp() / (2.0 * PI * a).sqrt();
    if x < a {
        result = -result;
    }
    result + erf_imp(y.sqrt(), true) / 2.0
}

pub fn gamma_q(a: f64, x: f64) -> f64 {
    gamma_incomplete_imp(a, x, true)
}

pub(super) fn gamma_incomplete_imp(a: f64, x: f64, want_upper: bool) -> f64 {
    if !(a > 0.0 && a.is_finite() && x >= 0.0) {
        return f64::NAN;
    }
    if x == 0.0 {
        return if want_upper { 1.0 } else { 0.0 };
    }
    if x.is_infinite() {
        return if want_upper { 0.0 } else { 1.0 };
    }
    let is_small_a = a < 30.0 && a <= x + 1.0 && x < LOG_MAX;
    let frac = a.fract();
    let sigma = (x - a) / a;
    let use_temme = a > 20.0
        && if a > 200.0 {
            20.0 / a > sigma * sigma
        } else {
            sigma.abs() < 0.4
        };

    let (result, is_upper) = if is_small_a && frac == 0.0 && x > 0.6 {
        (finite_gamma_q(a, x), true)
    } else if is_small_a && frac == 0.5 && x > 0.2 {
        (finite_half_gamma_q(a, x), true)
    } else if x < f64::EPSILON.sqrt() && a > 1.0 {
        let result = if a < 170.0 {
            x.powf(a) / gamma_imp(a + 1.0) * (1.0 - a * x / (a + 1.0))
        } else {
            // Both the power and the normalized lower tail underflow.
            0.0
        };
        (result, false)
    } else if x > 1000.0 && (a < x || (a - 50.0).abs() / x < 1.0) {
        let prefix = regularised_gamma_prefix(a, x) / x;
        (
            if prefix == 0.0 {
                0.0
            } else {
                prefix * incomplete_tgamma_large_x(a, x)
            },
            true,
        )
    } else if x < 0.5 && -0.4 / x.ln() >= a || (0.5..1.1).contains(&x) && x * 0.75 >= a {
        (tgamma_small_upper_part(a, x), true)
    } else if x >= 1.1 && use_temme {
        (igamma_temme_large(a, x), x >= a)
    } else if x >= 1.1 && x - 1.0 / (3.0 * x) >= a {
        let prefix = regularised_gamma_prefix(a, x);
        (
            if prefix == 0.0 {
                0.0
            } else {
                prefix * upper_gamma_fraction(a, x)
            },
            true,
        )
    } else {
        let prefix = regularised_gamma_prefix(a, x);
        if want_upper && prefix > a / f64::MAX {
            (-prefix * (lower_gamma_series(a, x, -a / prefix) / a), true)
        } else {
            (
                if prefix == 0.0 {
                    0.0
                } else {
                    prefix * (lower_gamma_series(a, x, 0.0) / a)
                },
                false,
            )
        }
    };

    let result = if result > 1.0 { 1.0 } else { result };
    if is_upper == want_upper {
        result
    } else {
        1.0 - result
    }
}

const LGAMMA_TO_THREE_P: [f64; 7] = [
    -0.180355685678449379109e-1,
    0.25126649619989678683e-1,
    0.494103151567532234274e-1,
    0.172491608709613993966e-1,
    -0.259453563205438108893e-3,
    -0.541009869215204396339e-3,
    -0.324588649825948492091e-4,
];

const LGAMMA_TO_THREE_Q: [f64; 8] = [
    0.1e1,
    0.196202987197795200688e1,
    0.148019669424231326694e1,
    0.541391432071720958364e0,
    0.988504251128010129477e-1,
    0.82130967464889339326e-2,
    0.224936291922115757597e-3,
    -0.223352763208617092964e-6,
];

const LGAMMA_TO_ONE_AND_HALF_P: [f64; 7] = [
    0.490622454069039543534e-1,
    -0.969117530159521214579e-1,
    -0.414983358359495381969e0,
    -0.406567124211938417342e0,
    -0.158413586390692192217e0,
    -0.240149820648571559892e-1,
    -0.100346687696279557415e-2,
];

const LGAMMA_TO_ONE_AND_HALF_Q: [f64; 7] = [
    0.1e1,
    0.302349829846463038743e1,
    0.348739585360723852576e1,
    0.191415588274426679201e1,
    0.507137738614363510846e0,
    0.577039722690451849648e-1,
    0.195768102601107189171e-2,
];

const LGAMMA_TO_TWO_P: [f64; 6] = [
    -0.292329721830270012337e-1,
    0.144216267757192309184e0,
    -0.142440390738631274135e0,
    0.542809694055053558157e-1,
    -0.850535976868336437746e-2,
    0.431171342679297331241e-3,
];

const LGAMMA_TO_TWO_Q: [f64; 7] = [
    0.1e1,
    -0.150169356054485044494e1,
    0.846973248876495016101e0,
    -0.220095151814995745555e0,
    0.25582797155975869989e-1,
    -0.100666795539143372762e-2,
    -0.827193521891290553639e-6,
];

const LANCZOS_P: [f64; 13] = [
    23531376880.41075968857200767445163675473,
    42919803642.64909876895789904700198885093,
    35711959237.35566804944018545154716670596,
    17921034426.03720969991975575445893111267,
    6039542586.35202800506429164430729792107,
    1439720407.311721673663223072794912393972,
    248874557.8620541565114603864132294232163,
    31426415.58540019438061423162831820536287,
    2876370.628935372441225409051620849613599,
    186056.2653952234950402949897160456992822,
    8071.672002365816210638002902272250613822,
    210.8242777515793458725097339207133627117,
    2.506628274631000270164908177133837338626,
];

const LANCZOS_Q: [f64; 13] = [
    0.0,
    39916800.0,
    120543840.0,
    150917976.0,
    105258076.0,
    45995730.0,
    13339535.0,
    2637558.0,
    357423.0,
    32670.0,
    1925.0,
    66.0,
    1.0,
];

const LANCZOS_EXP_SCALED_P: [f64; 13] = [
    56906521.91347156388090791033559122686859,
    103794043.1163445451906271053616070238554,
    86363131.28813859145546927288977868422342,
    43338889.32467613834773723740590533316085,
    14605578.08768506808414169982791359218571,
    3481712.15498064590882071018964774556468,
    601859.6171681098786670226533699352302507,
    75999.29304014542649875303443598909137092,
    6955.999602515376140356310115515198987526,
    449.9445569063168119446858607650988409623,
    19.51992788247617482847860966235652136208,
    0.5098416655656676188125178644804694509993,
    0.006061842346248906525783753964555936883222,
];

const TEMME_C0: [f64; 15] = [
    -0.33333333333333333,
    0.083333333333333333,
    -0.014814814814814815,
    0.0011574074074074074,
    0.0003527336860670194,
    -0.00017875514403292181,
    0.39192631785224378e-4,
    -0.21854485106799922e-5,
    -0.185406221071516e-5,
    0.8296711340953086e-6,
    -0.17665952736826079e-6,
    0.67078535434014986e-8,
    0.10261809784240308e-7,
    -0.43820360184533532e-8,
    0.91476995822367902e-9,
];

const TEMME_C1: [f64; 13] = [
    -0.0018518518518518519,
    -0.0034722222222222222,
    0.0026455026455026455,
    -0.00099022633744855967,
    0.00020576131687242798,
    -0.40187757201646091e-6,
    -0.18098550334489978e-4,
    0.76491609160811101e-5,
    -0.16120900894563446e-5,
    0.46471278028074343e-8,
    0.1378633446915721e-6,
    -0.5752545603517705e-7,
    0.11951628599778147e-7,
];

const TEMME_C2: [f64; 11] = [
    0.0041335978835978836,
    -0.0026813271604938272,
    0.00077160493827160494,
    0.20093878600823045e-5,
    -0.00010736653226365161,
    0.52923448829120125e-4,
    -0.12760635188618728e-4,
    0.34235787340961381e-7,
    0.13721957309062933e-5,
    -0.6298992138380055e-6,
    0.14280614206064242e-6,
];

const TEMME_C3: [f64; 9] = [
    0.00064943415637860082,
    0.00022947209362139918,
    -0.00046918949439525571,
    0.00026772063206283885,
    -0.75618016718839764e-4,
    -0.23965051138672967e-6,
    0.11082654115347302e-4,
    -0.56749528269915966e-5,
    0.14230900732435884e-5,
];

const TEMME_C4: [f64; 7] = [
    -0.0008618882909167117,
    0.00078403922172006663,
    -0.00029907248030319018,
    -0.14638452578843418e-5,
    0.66414982154651222e-4,
    -0.39683650471794347e-4,
    0.11375726970678419e-4,
];

const TEMME_C5: [f64; 9] = [
    -0.00033679855336635815,
    -0.69728137583658578e-4,
    0.00027727532449593921,
    -0.00019932570516188848,
    0.67977804779372078e-4,
    0.1419062920643967e-6,
    -0.13594048189768693e-4,
    0.80184702563342015e-5,
    -0.22914811765080952e-5,
];

const TEMME_C6: [f64; 7] = [
    0.00053130793646399222,
    -0.00059216643735369388,
    0.00027087820967180448,
    0.79023532326603279e-6,
    -0.81539693675619688e-4,
    0.56116827531062497e-4,
    -0.18329116582843376e-4,
];

const TEMME_C7: [f64; 5] = [
    0.00034436760689237767,
    0.51717909082605922e-4,
    -0.00033493161081142236,
    0.0002812695154763237,
    -0.00010976582244684731,
];

const TEMME_C8: [f64; 3] = [
    -0.00065262391859530942,
    0.00083949872067208728,
    -0.00043829709854172101,
];
