// From Boost.Math 1.84, special_functions/beta.hpp, regularized incomplete
// beta, including the series, fraction, finite sum, and BGRAT dispatch
// for the normalized values used by SPAdes.
// Copyright John Maddock 2006.
// Distributed under the Boost Software License, Version 1.0.

use super::gamma::{
    LANCZOS_G, LOG_MAX, LOG_MIN, MAX_SERIES_ITERATIONS, gamma_q, lanczos_sum_exp_g_scaled,
    regularised_gamma_prefix, tgamma_delta_ratio_imp_lanczos,
};
use std::f64::consts::{E, FRAC_PI_2};

pub fn ibeta(a: f64, b: f64, x: f64) -> f64 {
    ibeta_imp(a, b, x, false)
}

pub(super) fn ibeta_imp(mut a: f64, mut b: f64, mut x: f64, mut invert: bool) -> f64 {
    if !(a >= 0.0 && b >= 0.0 && a.is_finite() && b.is_finite() && (0.0..=1.0).contains(&x)) {
        return f64::NAN;
    }
    let mut y = 1.0 - x;
    if a == 0.0 {
        return if b == 0.0 {
            f64::NAN
        } else {
            probability(1.0, invert)
        };
    }
    if b == 0.0 || x == 0.0 {
        return probability(0.0, invert);
    }
    if x == 1.0 {
        return probability(1.0, invert);
    }
    if a == 0.5 && b == 0.5 {
        return (if invert { y } else { x }).sqrt().asin() / FRAC_PI_2;
    }
    if a == 1.0 {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut x, &mut y);
        invert = !invert;
    }
    if b == 1.0 {
        return if a == 1.0 {
            if invert { y } else { x }
        } else if invert {
            let log_x = if y < 0.5 { (-y).ln_1p() } else { x.ln() };
            -(a * log_x).exp_m1()
        } else if y < 0.5 {
            (a * (-y).ln_1p()).exp()
        } else {
            x.powf(a)
        };
    }

    if a.min(b) <= 1.0 {
        if x > 0.5 {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut x, &mut y);
            invert = !invert;
        }
        let both_small = a.max(b) <= 1.0;
        let series = if both_small {
            a >= 0.2_f64.min(b) || x.powf(a) <= 0.9
        } else {
            b <= 1.0 || (x < 0.1 && (b * x).powf(a) <= 0.7)
        };
        if series {
            return ibeta_series_probability(a, b, x, invert);
        }
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut x, &mut y);
        invert = !invert;
        if y >= 0.3 {
            return ibeta_series_probability(a, b, x, invert);
        }
        let offset = if invert { -1.0 } else { 0.0 };
        let result = if both_small || a < 15.0 {
            let step = ibeta_a_step(a, b, x, y, 20);
            beta_small_b_large_a_series(a + 20.0, b, x, y, step + offset)
        } else {
            beta_small_b_large_a_series(a, b, x, y, offset)
        };
        return if invert { -result } else { result };
    }

    // Both shape parameters are above one. Orient around the mean.
    let lambda = if a < b {
        a - (a + b) * x
    } else {
        (a + b) * y - b
    };
    if lambda < 0.0 {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut x, &mut y);
        invert = !invert;
    }
    if b < 40.0 {
        if a.fract() == 0.0 && b.fract() == 0.0 && a < f64::from(i32::MAX - 100) && y != 1.0 {
            let k = a as u32 - 1;
            return probability(binomial_ccdf(b as u32 + k, k, x, y), invert);
        }
        if b * x <= 0.7 {
            return ibeta_series_probability(a, b, x, invert);
        }
        let mut n = b.floor();
        if n == b {
            n -= 1.0;
        }
        let bbar = b - n;
        let mut step = ibeta_a_step(bbar, a, y, x, n as u32);
        if a > 15.0 {
            let result = beta_small_b_large_a_series(a, bbar, x, y, step);
            // The f64 BGRAT gamma terms can underflow before the total
            // probability does. The direct fraction avoids that reduction.
            if result < f64::MIN_POSITIVE.sqrt() {
                return probability(ibeta_fraction2(a, b, x, y), invert);
            }
            return probability(result, invert);
        }
        step += ibeta_a_step(a, bbar, x, y, 20);
        if invert {
            step -= 1.0;
        }
        let result = beta_small_b_large_a_series(a + 20.0, bbar, x, y, step);
        return if invert { -result } else { result };
    }
    let fraction = ibeta_fraction2(a, b, x, y);
    probability(fraction.clamp(0.0, 1.0), invert)
}

fn probability(p: f64, invert: bool) -> f64 {
    if invert { 1.0 - p } else { p }
}

fn ibeta_power_terms(a: f64, b: f64, x: f64, y: f64) -> f64 {
    let c = a + b;
    let agh = a + LANCZOS_G - 0.5;
    let bgh = b + LANCZOS_G - 0.5;
    let cgh = c + LANCZOS_G - 0.5;
    let mut result =
        lanczos_sum_exp_g_scaled(c) / (lanczos_sum_exp_g_scaled(a) * lanczos_sum_exp_g_scaled(b));
    result *= (bgh / E).sqrt();
    result *= (agh / cgh).sqrt();

    let l1 = (x * b - y * agh) / agh;
    let l2 = (y * a - x * bgh) / bgh;
    let b1 = x * cgh / agh;
    let b2 = y * cgh / bgh;
    if l1.abs().min(l2.abs()) < 0.2 {
        if l1 * l2 > 0.0 || a.min(b) < 1.0 {
            let al = if l1.abs() < 0.1 {
                a * l1.ln_1p()
            } else {
                a * b1.ln()
            };
            let bl = if l2.abs() < 0.1 {
                b * l2.ln_1p()
            } else {
                b * b2.ln()
            };
            if al >= LOG_MAX || al <= LOG_MIN || bl >= LOG_MAX || bl <= LOG_MIN {
                return (al + bl + result.ln()).exp();
            }
            result *= al.exp();
            result *= bl.exp();
        } else if l1.abs().max(l2.abs()) < 0.5 {
            let ratio = b / a;
            let power = if (a < b && ratio * l2 < 0.1) || (a >= b && l1 / ratio > 0.1) {
                let l3 = (ratio * l2.ln_1p()).exp_m1();
                a * (l1 + l3 + l3 * l1).ln_1p()
            } else {
                let l3 = (l1.ln_1p() / ratio).exp_m1();
                b * (l2 + l3 + l3 * l2).ln_1p()
            };
            result *= power.exp();
        } else {
            let l = if l1.abs() < l2.abs() {
                a * l1.ln_1p() + b * b2.ln()
            } else {
                b * l2.ln_1p() + a * b1.ln()
            };
            return if l <= LOG_MIN || l >= LOG_MAX {
                (l + result.ln()).exp()
            } else {
                result * l.exp()
            };
        }
    } else {
        let al = a * b1.ln();
        let bl = b * b2.ln();
        if al >= LOG_MAX || al <= LOG_MIN || bl >= LOG_MAX || bl <= LOG_MIN {
            return (bl + al + result.ln()).exp();
        }
        result *= b1.powf(a) * b2.powf(b);
    }
    result
}

fn ibeta_series_probability(a: f64, b: f64, x: f64, invert: bool) -> f64 {
    if invert {
        -ibeta_series(a, b, x, -1.0)
    } else {
        ibeta_series(a, b, x, 0.0)
    }
}

fn ibeta_series(a: f64, b: f64, x: f64, mut result: f64) -> f64 {
    let c = a + b;
    let agh = a + LANCZOS_G - 0.5;
    let bgh = b + LANCZOS_G - 0.5;
    let cgh = c + LANCZOS_G - 0.5;
    let quotient =
        lanczos_sum_exp_g_scaled(c) / (lanczos_sum_exp_g_scaled(a) * lanczos_sum_exp_g_scaled(b));
    let l1 = (cgh / bgh).ln() * (b - 0.5);
    let l2 = (x * cgh / agh).ln() * a;
    let mut term = if (LOG_MIN..LOG_MAX).contains(&l1) && (LOG_MIN..LOG_MAX).contains(&l2) {
        let power = if a * b < bgh * 10.0 {
            ((b - 0.5) * (a / bgh).ln_1p()).exp()
        } else {
            (cgh / bgh).powf(b - 0.5)
        };
        quotient * power * (x * cgh / agh).powf(a) * (agh / E).sqrt()
    } else {
        (quotient.ln() + l1 + l2 + (agh.ln() - 1.0) / 2.0).exp()
    };
    if term == 0.0 {
        return result;
    }
    let mut apn = a;
    let mut poch = 1.0 - b;
    for n in 1..=MAX_SERIES_ITERATIONS {
        let next = term / apn;
        result += next;
        if next.abs() <= result.abs() * f64::EPSILON {
            return result;
        }
        apn += 1.0;
        term *= poch * x / n as f64;
        poch += 1.0;
    }
    f64::NAN
}

fn ibeta_fraction2(a: f64, b: f64, x: f64, y: f64) -> f64 {
    let prefix = ibeta_power_terms(a, b, x, y);
    if prefix == 0.0 {
        return 0.0;
    }
    let tiny = f64::MIN_POSITIVE;
    let mut f = a * (a * y - b * x + 1.0) / (a + 1.0);
    if f == 0.0 {
        f = tiny;
    }
    let mut c = f;
    let mut d: f64 = 0.0;
    for m in 1..=MAX_SERIES_ITERATIONS {
        let m = m as f64;
        let denom = a + 2.0 * m - 1.0;
        let an = (a + m - 1.0) * (a + b + m - 1.0) * m * (b - m) * x * x / (denom * denom);
        let bn = m
            + (m * (b - m) * x) / denom
            + ((a + m) * (a * y - b * x + 1.0 + m * (2.0 - x))) / (a + 2.0 * m + 1.0);
        d = bn + an * d;
        if d == 0.0 {
            d = tiny;
        }
        c = bn + an / c;
        if c == 0.0 {
            c = tiny;
        }
        d = 1.0 / d;
        let ratio = c * d;
        f *= ratio;
        if (ratio - 1.0).abs() <= f64::EPSILON {
            return prefix / f;
        }
    }
    f64::NAN
}

fn ibeta_a_step(a: f64, b: f64, x: f64, y: f64, k: u32) -> f64 {
    let prefix = ibeta_power_terms(a, b, x, y) / a;
    if prefix == 0.0 {
        return prefix;
    }

    let mut sum = 1.0;
    let mut term = 1.0;
    for i in 0..k.saturating_sub(1) {
        let i = f64::from(i);
        term *= (a + b + i) * x / (a + i + 1.0);
        sum += term;
    }
    prefix * sum
}

const FACTORIALS: [f64; 61] = {
    let mut values = [1.0; 61];
    let mut i = 2;
    while i < values.len() {
        values[i] = values[i - 1] * i as f64;
        i += 1;
    }
    values
};

// DiDonato and Morris's BGRAT series, equations 9 through 9.6.
fn beta_small_b_large_a_series(a: f64, b: f64, x: f64, y: f64, s0: f64) -> f64 {
    let bm1 = b - 1.0;
    let t = a + bm1 / 2.0;
    let lx = if y < 0.35 { (-y).ln_1p() } else { x.ln() };
    let u = -t * lx;
    let h = regularised_gamma_prefix(b, u);
    if h <= f64::MIN_POSITIVE {
        return s0;
    }
    let mut prefix = h / tgamma_delta_ratio_imp_lanczos(a, b);
    prefix /= t.powf(b);

    let mut p = [0.0; 30];
    p[0] = 1.0;
    let mut j = gamma_q(b, u) / h;
    let mut sum = s0 + prefix * j;
    let lx2 = (lx / 2.0) * (lx / 2.0);
    let mut lxp = 1.0;
    let t4 = 4.0 * t * t;
    let mut b2n = b;

    for n in 1..p.len() {
        for m in 1..n {
            p[n] += ((m as f64) * b - n as f64) * p[n - m] / FACTORIALS[2 * m + 1];
        }
        p[n] /= n as f64;
        p[n] += bm1 / FACTORIALS[2 * n + 1];

        j = (b2n * (b2n + 1.0) * j + (u + b2n + 1.0) * lxp) / t4;
        lxp *= lx2;
        b2n += 2.0;

        let r = prefix * p[n] * j;
        sum += r;
        if if r > 1.0 {
            r.abs() < (f64::EPSILON * sum).abs()
        } else {
            (r / f64::EPSILON).abs() < sum.abs()
        } {
            break;
        }
    }
    sum
}

fn binomial_ccdf(n: u32, k: u32, x: f64, y: f64) -> f64 {
    let mut result = x.powf(f64::from(n));
    if result > f64::MIN_POSITIVE {
        let mut term = result;
        for i in (k + 1..n).rev() {
            term *= f64::from(i + 1) * y / (f64::from(n - i) * x);
            result += term;
        }
        return result;
    }

    // Seed above the mode so the recurrence has a representable start.
    let start = ((f64::from(n) * x) as u32).max(k + 2).min(n);
    let pmf = |i| {
        if i == n {
            x.powf(f64::from(n))
        } else {
            let a = f64::from(i);
            let b = f64::from(n - i);
            ibeta_power_terms(a, b, x, y) * (f64::from(n) / a / b)
        }
    };
    result = pmf(start);
    if result == 0.0 {
        return (k + 1..start).rev().fold(0.0, |sum, i| sum + pmf(i));
    }

    let mut term = result;
    let start_term = result;
    for i in (k + 1..start).rev() {
        term *= f64::from(i + 1) * y / (f64::from(n - i) * x);
        result += term;
    }
    term = start_term;
    for i in start + 1..=n {
        term *= f64::from(n - i + 1) * x / (f64::from(i) * y);
        result += term;
    }
    result
}
