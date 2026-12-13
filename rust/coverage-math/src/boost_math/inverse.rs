// From Boost.Math 1.84, special_functions/detail/{gamma_inva,ibeta_inv_ab,erf_inv}.hpp.
// Copyright John Maddock 2006.
// Distributed under the Boost Software License, Version 1.0.

use super::{
    beta::ibeta_imp, evaluate_rational, gamma::gamma_incomplete_imp, roots::bracket_and_solve_root,
};
use std::f64::consts::SQRT_2;

pub fn gamma_q_inva(x: f64, q: f64) -> f64 {
    if q == 0.0 {
        return f64::MIN_POSITIVE;
    }
    if !(x > 0.0 && x.is_finite() && q > 0.0 && q < 1.0) {
        return f64::NAN;
    }
    let p = 1.0 - q;
    let f = |a| {
        if p < q {
            gamma_incomplete_imp(a, x, false) - p
        } else {
            q - gamma_incomplete_imp(a, x, true)
        }
    };
    let mut factor = 8.0;
    let guess = if x >= 1.0 {
        let guess = 1.0 + inverse_poisson_cornish_fisher(x, q, p);
        if x > 5.0 {
            factor = if x > 1000.0 {
                f64::from(1.01_f32)
            } else if x > 50.0 {
                f64::from(1.1_f32)
            } else if guess > 10.0 {
                1.25
            } else {
                2.0
            };
            if guess < 1.1 {
                factor = 8.0;
            }
        }
        guess
    } else if x > 0.5 {
        x * f64::from(1.2_f32)
    } else {
        f64::from(-0.4_f32) / x.ln()
    };
    bracket_and_solve_root(f, guess, factor)
}

fn inverse_poisson_cornish_fisher(lambda: f64, p: f64, q: f64) -> f64 {
    let sigma = lambda.sqrt();
    let x = normal_quantile(p, q);
    let skewness = 1.0 / sigma;
    let w = x + skewness * (x * x - 1.0) / 6.0;
    (lambda + sigma * w).max(f64::MIN_POSITIVE)
}

pub fn ibeta_inva(b: f64, x: f64, p: f64) -> f64 {
    if p == 1.0 {
        return f64::MIN_POSITIVE;
    }
    if !(b > 0.0 && b.is_finite() && x > 0.0 && x < 1.0 && p > 0.0 && p < 1.0) {
        return f64::NAN;
    }
    let q = 1.0 - p;
    let f = |a| {
        if p < q {
            ibeta_imp(a, b, x, false) - p
        } else {
            q - ibeta_imp(a, b, x, true)
        }
    };
    let sf = 1.0 - x;
    let mut guess = 0.0;
    let mut factor = 5.0;
    if b * b * b * q * sf > 0.005 {
        guess = 1.0 + inverse_negative_binomial_cornish_fisher(b, sf, x, q, p);
    }
    // The earlier b/2 or 2*b initial guess (capped at 1) is overwritten here
    // when the negative-binomial approximation is not used.
    if guess < 10.0 {
        guess = (if p < q { b * 2.0 } else { b / 2.0 }).min(10.0);
    } else {
        factor = if p < f64::EPSILON.sqrt() {
            2.0
        } else if guess < 20.0 {
            f64::from(1.2_f32)
        } else {
            f64::from(1.1_f32)
        };
    }
    bracket_and_solve_root(f, guess, factor)
}

fn inverse_negative_binomial_cornish_fisher(n: f64, sf: f64, sfc: f64, p: f64, q: f64) -> f64 {
    let m = n * sfc / sf;
    let t = (n * sfc).sqrt();
    let sigma = t / sf;
    let sk = (1.0 + sfc) / t;
    let k = (6.0 - sf * (5.0 + sfc)) / (n * sfc);
    let x = normal_quantile(p, q);
    let x2 = x * x;
    let mut w = x + sk * (x2 - 1.0) / 6.0;
    if n >= 10.0 {
        w += k * x * (x2 - 3.0) / 24.0 + sk * sk * x * (2.0 * x2 - 5.0) / -36.0;
    }
    (m + sigma * w).max(f64::MIN_POSITIVE)
}

fn normal_quantile(p: f64, q: f64) -> f64 {
    let q_erf = p.min(q) * 2.0;
    let x = erf_inv_imp(1.0 - q_erf, q_erf) * SQRT_2;
    if p < 0.5 { -x } else { x }
}

fn erf_inv_imp(p: f64, q: f64) -> f64 {
    if p <= 0.5 {
        let g = p * (p + 10.0);
        let r = evaluate_rational(&INV_SMALL_P, &INV_SMALL_Q, p);
        g * 0.08913147449493408203125 + g * r
    } else if q >= 0.25 {
        let g = (-2.0 * q.ln()).sqrt();
        let r = evaluate_rational(&INV_CENTRAL_P, &INV_CENTRAL_Q, q - 0.25);
        g / (2.249481201171875 + r)
    } else {
        let x = (-q.ln()).sqrt();
        let (y, r) = if x < 3.0 {
            (
                0.807220458984375,
                evaluate_rational(&INV_TO_THREE_P, &INV_TO_THREE_Q, x - 1.125),
            )
        } else if x < 6.0 {
            (
                0.93995571136474609375,
                evaluate_rational(&INV_TO_SIX_P, &INV_TO_SIX_Q, x - 3.0),
            )
        } else if x < 18.0 {
            (
                0.98362827301025390625,
                evaluate_rational(&INV_TO_EIGHTEEN_P, &INV_TO_EIGHTEEN_Q, x - 6.0),
            )
        } else if x < 44.0 {
            (
                0.99714565277099609375,
                evaluate_rational(&INV_TO_FORTY_FOUR_P, &INV_TO_FORTY_FOUR_Q, x - 18.0),
            )
        } else {
            (
                0.99941349029541015625,
                evaluate_rational(&INV_TAIL_P, &INV_TAIL_Q, x - 44.0),
            )
        };
        y * x + r * x
    }
}

const INV_SMALL_P: [f64; 8] = [
    -0.000508781949658280665617,
    -0.00836874819741736770379,
    0.0334806625409744615033,
    -0.0126926147662974029034,
    -0.0365637971411762664006,
    0.0219878681111168899165,
    0.00822687874676915743155,
    -0.00538772965071242932965,
];

const INV_SMALL_Q: [f64; 10] = [
    1.0,
    -0.970005043303290640362,
    -1.56574558234175846809,
    1.56221558398423026363,
    0.662328840472002992063,
    -0.71228902341542847553,
    -0.0527396382340099713954,
    0.0795283687341571680018,
    -0.00233393759374190016776,
    0.000886216390456424707504,
];

const INV_CENTRAL_P: [f64; 9] = [
    -0.202433508355938759655,
    0.105264680699391713268,
    8.37050328343119927838,
    17.6447298408374015486,
    -18.8510648058714251895,
    -44.6382324441786960818,
    17.445385985570866523,
    21.1294655448340526258,
    -3.67192254707729348546,
];

const INV_CENTRAL_Q: [f64; 9] = [
    1.0,
    6.24264124854247537712,
    3.9713437953343869095,
    -28.6608180499800029974,
    -20.1432634680485188801,
    48.5609213108739935468,
    10.8268667355460159008,
    -22.6436933413139721736,
    1.72114765761200282724,
];

const INV_TO_THREE_P: [f64; 11] = [
    -0.131102781679951906451,
    -0.163794047193317060787,
    0.117030156341995252019,
    0.387079738972604337464,
    0.337785538912035898924,
    0.142869534408157156766,
    0.0290157910005329060432,
    0.00214558995388805277169,
    -0.679465575181126350155e-6,
    0.285225331782217055858e-7,
    -0.681149956853776992068e-9,
];

const INV_TO_THREE_Q: [f64; 8] = [
    1.0,
    3.46625407242567245975,
    5.38168345707006855425,
    4.77846592945843778382,
    2.59301921623620271374,
    0.848854343457902036425,
    0.152264338295331783612,
    0.01105924229346489121,
];

const INV_TO_SIX_P: [f64; 9] = [
    -0.0350353787183177984712,
    -0.00222426529213447927281,
    0.0185573306514231072324,
    0.00950804701325919603619,
    0.00187123492819559223345,
    0.000157544617424960554631,
    0.460469890584317994083e-5,
    -0.230404776911882601748e-9,
    0.266339227425782031962e-11,
];

const INV_TO_SIX_Q: [f64; 7] = [
    1.0,
    1.3653349817554063097,
    0.762059164553623404043,
    0.220091105764131249824,
    0.0341589143670947727934,
    0.00263861676657015992959,
    0.764675292302794483503e-4,
];

const INV_TO_EIGHTEEN_P: [f64; 9] = [
    -0.0167431005076633737133,
    -0.00112951438745580278863,
    0.00105628862152492910091,
    0.000209386317487588078668,
    0.149624783758342370182e-4,
    0.449696789927706453732e-6,
    0.462596163522878599135e-8,
    -0.281128735628831791805e-13,
    0.99055709973310326855e-16,
];

const INV_TO_EIGHTEEN_Q: [f64; 7] = [
    1.0,
    0.591429344886417493481,
    0.138151865749083321638,
    0.0160746087093676504695,
    0.000964011807005165528527,
    0.275335474764726041141e-4,
    0.282243172016108031869e-6,
];

const INV_TO_FORTY_FOUR_P: [f64; 8] = [
    -0.0024978212791898131227,
    -0.779190719229053954292e-5,
    0.254723037413027451751e-4,
    0.162397777342510920873e-5,
    0.396341011304801168516e-7,
    0.411632831190944208473e-9,
    0.145596286718675035587e-11,
    -0.116765012397184275695e-17,
];

const INV_TO_FORTY_FOUR_Q: [f64; 7] = [
    1.0,
    0.207123112214422517181,
    0.0169410838120975906478,
    0.000690538265622684595676,
    0.145007359818232637924e-4,
    0.144437756628144157666e-6,
    0.509761276599778486139e-9,
];

const INV_TAIL_P: [f64; 8] = [
    -0.000539042911019078575891,
    -0.28398759004727721098e-6,
    0.899465114892291446442e-6,
    0.229345859265920864296e-7,
    0.225561444863500149219e-9,
    0.947846627503022684216e-12,
    0.135880130108924861008e-14,
    -0.348890393399948882918e-21,
];

const INV_TAIL_Q: [f64; 7] = [
    1.0,
    0.0845746234001899436914,
    0.00282092984726264681981,
    0.468292921940894236786e-4,
    0.399968812193862100054e-6,
    0.161809290887904476097e-8,
    0.231558608310259605225e-11,
];
