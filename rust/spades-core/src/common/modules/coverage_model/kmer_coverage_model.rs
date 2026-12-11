// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::{c_int, c_uint, c_void};
use std::io;
use std::ptr::NonNull;

use crate::common::math::smooth::{SmoothEndRule, smooth_3rs3r};
use crate::common::math::xmath::round;

const MAX_COPY: usize = 10;
const EM_DIMENSION: usize = 6;
const ERROR_PROBABILITY_TOLERANCE: f64 = 1e-8;
const NLOPT_ROUNDOFF_LIMITED: c_int = -4;

type Objective = unsafe extern "C" fn(c_uint, *const f64, *mut f64, *mut c_void) -> f64;

unsafe extern "C" {
    fn spades_boost_zeta(exponent: f64) -> f64;
    fn spades_boost_skew_normal_pdf(value: f64, location: f64, scale: f64, shape: f64) -> f64;
    fn spades_nlopt_create_nelder_mead(dimension: c_uint) -> *mut c_void;
    fn nlopt_destroy(optimizer: *mut c_void);
    fn nlopt_set_max_objective(
        optimizer: *mut c_void,
        objective: Objective,
        data: *mut c_void,
    ) -> c_int;
    fn nlopt_set_maxeval(optimizer: *mut c_void, max_eval: c_int) -> c_int;
    fn nlopt_set_xtol_rel(optimizer: *mut c_void, relative_tolerance: f64) -> c_int;
    fn nlopt_set_ftol_rel(optimizer: *mut c_void, relative_tolerance: f64) -> c_int;
    fn nlopt_optimize(optimizer: *mut c_void, point: *mut f64, result: *mut f64) -> c_int;
    fn nlopt_force_stop(optimizer: *mut c_void) -> c_int;
}

struct Optimizer(NonNull<c_void>);

impl Optimizer {
    fn new() -> io::Result<Self> {
        // SAFETY: Fixed dimension matches the objective and point array.
        let pointer = unsafe { spades_nlopt_create_nelder_mead(EM_DIMENSION as c_uint) };
        NonNull::new(pointer)
            .map(Self)
            .ok_or_else(|| io::Error::from(io::ErrorKind::OutOfMemory))
    }

    fn maximize(
        &mut self,
        point: &mut [f64; EM_DIMENSION],
        coverage: &[usize],
        posterior: &[f64],
        max_eval: Option<c_int>,
    ) -> io::Result<()> {
        let optimizer = self.0.as_ptr();
        let mut data = CovModelLogLikeEmData {
            coverage,
            posterior,
            optimizer,
            invalid_distribution: false,
        };
        let mut value = 0.0;
        // SAFETY: NLopt borrows the point and the objective data synchronously.
        // The data remains live during optimization and the optimizer does not
        // access it after this call. Both arrays have their declared sizes.
        let status = unsafe {
            check_nlopt(nlopt_set_max_objective(
                optimizer,
                cov_model_log_like_em_callback,
                (&raw mut data).cast(),
            ))?;
            if let Some(max_eval) = max_eval {
                check_nlopt(nlopt_set_maxeval(optimizer, max_eval))?;
            }
            check_nlopt(nlopt_set_xtol_rel(optimizer, 1e-8))?;
            check_nlopt(nlopt_set_ftol_rel(optimizer, 1e-8))?;
            nlopt_optimize(optimizer, point.as_mut_ptr(), &mut value)
        };
        if data.invalid_distribution {
            return Err(invalid_distribution());
        }
        if status != NLOPT_ROUNDOFF_LIMITED {
            check_nlopt(status)?;
        }
        Ok(())
    }
}

impl Drop for Optimizer {
    fn drop(&mut self) {
        // SAFETY: Each successful create call has one owner.
        unsafe { nlopt_destroy(self.0.as_ptr()) };
    }
}

fn check_nlopt(status: c_int) -> io::Result<()> {
    if status < 0 {
        Err(io::Error::other(format!(
            "NLopt coverage model error ({status})"
        )))
    } else {
        Ok(())
    }
}

fn invalid_distribution() -> io::Error {
    io::Error::other("could not evaluate the coverage model distribution")
}

fn dzeta(x: f64, p: f64) -> Option<f64> {
    // SAFETY: The bridge catches Boost exceptions and returns NaN on failure.
    let zeta = unsafe { spades_boost_zeta(p + 1.0) };
    (!zeta.is_nan()).then(|| x.powf(-p - 1.0) / zeta)
}

fn perr(i: usize, scale: f64, shape: f64) -> f64 {
    (1.0 + shape * (i - 1) as f64 / scale).powf(-1.0 / shape)
        - (1.0 + shape * i as f64 / scale).powf(-1.0 / shape)
}

fn pgood(
    i: usize,
    zp: f64,
    mean: f64,
    sd: f64,
    shape: f64,
    mix_probs: Option<&[f64; MAX_COPY]>,
) -> Option<f64> {
    let mut result = 0.0;
    for copy in 0..MAX_COPY {
        let count = (copy + 1) as f64;
        let probability = match mix_probs {
            Some(mix_probs) => mix_probs[copy],
            None => dzeta(count, zp)?,
        };
        // SAFETY: The bridge catches Boost exceptions and returns NaN on failure.
        let density = unsafe {
            spades_boost_skew_normal_pdf(i as f64, count * mean, sd * count.sqrt(), shape)
        };
        if density.is_nan() {
            return None;
        }
        result += probability * density;
    }
    Some(result)
}

// Kept with the source model, which fits through the EM objective below.
#[allow(dead_code)]
struct CovModelLogLike<'a> {
    cov: &'a [usize],
}

#[allow(dead_code)]
impl<'a> CovModelLogLike<'a> {
    fn new(cov: &'a [usize]) -> Self {
        Self { cov }
    }

    fn get_n(&self) -> usize {
        7
    }

    fn eval_(&self, x: &[f64; 7]) -> Option<f64> {
        let [zp, p, shape, mean, sd, scale, shape2] = *x;
        if zp <= 1.0
            || shape <= 0.0
            || sd <= 0.0
            || p < 1e-9
            || p > 1.0 - 1e-9
            || mean <= 0.0
            || scale <= 0.0
            || !x.iter().all(|value| value.is_finite())
        {
            return Some(f64::INFINITY);
        }

        let mut kmer_probs = vec![0.0; self.cov.len()];
        for (i, probability) in kmer_probs.iter_mut().enumerate() {
            *probability += p * perr(i + 1, scale, shape);
        }
        for (i, probability) in kmer_probs.iter_mut().enumerate() {
            *probability += (1.0 - p) * pgood(i + 1, zp, mean, sd, shape2, None)?;
        }

        let mut result = 0.0;
        for (&count, &probability) in self.cov.iter().zip(&kmer_probs) {
            result += count as f64 * probability.ln();
        }
        Some(-result)
    }
}

struct CovModelLogLikeEmData<'a> {
    coverage: &'a [usize],
    posterior: &'a [f64],
    optimizer: *mut c_void,
    invalid_distribution: bool,
}

unsafe extern "C" fn cov_model_log_like_em_callback(
    n: c_uint,
    x: *const f64,
    _gradient: *mut f64,
    data: *mut c_void,
) -> f64 {
    if n as usize != EM_DIMENSION {
        return f64::NEG_INFINITY;
    }

    // SAFETY: Nelder-Mead supplies the declared array and the same user data
    // pointer passed to nlopt_set_max_objective. It calls this synchronously.
    let (x, data) = unsafe {
        (
            &*x.cast::<[f64; EM_DIMENSION]>(),
            &mut *data.cast::<CovModelLogLikeEmData<'_>>(),
        )
    };
    if let Some(value) = cov_model_log_like_em(x, data.coverage, data.posterior) {
        return value;
    }
    data.invalid_distribution = true;
    // SAFETY: The same live optimizer is invoking the objective. NLopt
    // supports requesting a force stop from within an objective callback.
    unsafe { nlopt_force_stop(data.optimizer) };
    f64::INFINITY
}

fn cov_model_log_like_em(x: &[f64; EM_DIMENSION], cov: &[usize], posterior: &[f64]) -> Option<f64> {
    let [zp, shape, mean, sd, scale, shape2] = *x;
    if zp <= 1.0
        || shape <= 0.0
        || sd <= 0.0
        || mean <= 0.0
        || scale <= 0.0
        || !x.iter().all(|value| value.is_finite())
    {
        return Some(f64::NEG_INFINITY);
    }

    let mut kmer_probs = vec![0.0; cov.len()];
    for (i, probability) in kmer_probs.iter_mut().enumerate() {
        if cov[i] == 0 {
            continue;
        }
        *probability += posterior[i] * perr(i + 1, scale, shape).ln();
    }

    let mut mix_probs = [0.0; MAX_COPY];
    for (copy, probability) in mix_probs.iter_mut().enumerate() {
        *probability = dzeta((copy + 1) as f64, zp)?;
    }
    for (i, probability) in kmer_probs.iter_mut().enumerate() {
        if cov[i] == 0 {
            continue;
        }
        let mut value = pgood(i + 1, zp, mean, sd, shape2, Some(&mix_probs))?.ln();
        if !value.is_finite() {
            value = -1000.0;
        }
        *probability += (1.0 - posterior[i]) * value;
    }

    let mut result = 0.0;
    for (&count, &probability) in cov.iter().zip(&kmer_probs) {
        result += count as f64 * probability;
    }
    Some(result)
}

fn e_step(x: &[f64; EM_DIMENSION], p: f64, count: usize) -> io::Result<Vec<f64>> {
    let [zp, shape, mean, sd, scale, shape2] = *x;
    let mut posterior = Vec::with_capacity(count);
    for i in 0..count {
        let error = p * perr(i + 1, scale, shape);
        let good = pgood(i + 1, zp, mean, sd, shape2, None).ok_or_else(invalid_distribution)?;
        let value = error / (error + (1.0 - p) * good);
        posterior.push(if value.is_finite() { value } else { 1.0 });
    }
    Ok(posterior)
}

pub struct KmerCoverageModel<'a> {
    cov: &'a [usize],
    max_cov: usize,
    valley: usize,
    error_threshold: usize,
    low_threshold: usize,
    genome_size: usize,
    probability_threshold: f64,
    strong_probability_threshold: f64,
    mean_coverage: f64,
    sd_coverage: f64,
    converged: bool,
}

impl<'a> KmerCoverageModel<'a> {
    pub fn new(
        cov: &'a [usize],
        probability_threshold: f64,
        strong_probability_threshold: f64,
    ) -> Self {
        Self {
            cov,
            max_cov: 0,
            valley: 0,
            error_threshold: 0,
            low_threshold: 0,
            genome_size: 0,
            probability_threshold,
            strong_probability_threshold,
            mean_coverage: 0.0,
            sd_coverage: 0.0,
            converged: false,
        }
    }

    pub fn get_error_threshold(&self) -> usize {
        self.error_threshold
    }

    pub fn get_low_threshold(&self) -> usize {
        self.low_threshold
    }

    pub fn get_genome_size(&self) -> usize {
        self.genome_size
    }

    pub fn get_mean_coverage(&self) -> f64 {
        self.mean_coverage
    }

    pub fn get_sd_coverage(&self) -> f64 {
        self.sd_coverage
    }

    pub fn converged(&self) -> bool {
        self.converged
    }

    fn estimate_valley(&self) -> usize {
        let mut smoothed = Vec::new();
        smooth_3rs3r(&mut smoothed, self.cov, SmoothEndRule::Tukey, false);

        smoothed
            .windows(2)
            .take_while(|bins| bins[1] < bins[0])
            .count()
    }

    pub fn fit(&mut self) -> io::Result<()> {
        if self.cov.len() <= 10 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid kmer coverage histogram, make sure that the coverage is indeed uniform",
            ));
        }

        self.valley = self.estimate_valley();
        self.max_cov = self.valley + 1;
        let Some(&initial_peak) = self.cov.get(self.max_cov) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "The kmer coverage histogram has no bins after its first valley",
            ));
        };
        let mut max_hist = initial_peak;
        for i in self.valley + 1..self.cov.len() {
            if self.cov[i] > max_hist {
                max_hist = self.cov[i];
                self.max_cov = i;
            }
        }

        let second_valley = (2 * self.max_cov - self.valley).min(self.cov.len());
        let after_valley = self.cov[self.valley + 1..second_valley]
            .iter()
            .fold(0usize, |total, &count| total.wrapping_add(count));
        let mut cumulative = 0usize;
        for i in self.valley + 1..second_valley {
            if cumulative > after_valley / 2 {
                self.max_cov = i.max(self.max_cov);
                break;
            }
            cumulative = cumulative.wrapping_add(self.cov[i]);
        }

        let distance_to_valley = self.max_cov - self.valley;
        let mut mvals = vec![0; 1 + distance_to_valley];
        mvals[0] = self.cov[self.max_cov];
        let mut tmadcov = mvals[0];
        let deviation_limit = distance_to_valley.min(self.cov.len() - self.max_cov);
        for (i, value) in mvals.iter_mut().enumerate().take(deviation_limit).skip(1) {
            *value = self.cov[self.max_cov + i].wrapping_add(self.cov[self.max_cov - i]);
            tmadcov = tmadcov.wrapping_add(*value);
        }
        let mut madcov = 0usize;
        let mut cov_sd = (self.max_cov.wrapping_mul(5) as f64).sqrt();
        for (i, &value) in mvals.iter().enumerate().take(distance_to_valley) {
            if madcov > tmadcov / 2 {
                cov_sd = i as f64;
                break;
            }
            madcov = madcov.wrapping_add(value);
        }
        cov_sd *= 1.4826;

        let mut before_valley = 0usize;
        let mut total = 0usize;
        for (i, &count) in self.cov.iter().enumerate() {
            if i <= self.valley {
                before_valley = before_valley.wrapping_add(count);
            }
            total = total.wrapping_add(count);
        }
        let mut error_probability = before_valley as f64 / total as f64;
        error_probability = error_probability.min(1.0 - 1e-3);
        error_probability = error_probability.max(1e-3);

        // The C++ source defines bounds but leaves the optimizer unconstrained.
        let mut x = [3.0, 3.0, self.max_cov as f64, cov_sd, 1.0, 0.0];
        let good_cov = &self.cov[..self.cov.len().min(5 * MAX_COPY * self.max_cov / 4)];
        let mut previous_error_probability = 2.0;
        let mut iteration: c_int = 1;
        while (previous_error_probability - error_probability).abs() > ERROR_PROBABILITY_TOLERANCE {
            let posterior = e_step(&x, error_probability, good_cov.len())?;
            previous_error_probability = error_probability;
            error_probability = 0.0;
            for (&probability, &count) in posterior.iter().zip(good_cov) {
                error_probability += probability * count as f64;
            }
            error_probability /= total as f64;

            let last_iteration = (previous_error_probability - error_probability).abs()
                <= ERROR_PROBABILITY_TOLERANCE;
            let max_evaluations =
                (!last_iteration).then(|| (5 * EM_DIMENSION as c_int) * iteration);
            Optimizer::new()?.maximize(&mut x, good_cov, &posterior, max_evaluations)?;
            iteration += 1;
        }

        let delta = x[5] / (1.0 + x[5] * x[5]).sqrt();
        self.mean_coverage = x[2] + x[3] * delta * (2.0 / std::f64::consts::PI).sqrt();
        self.sd_coverage = x[3] * (1.0 - 2.0 * delta * delta / std::f64::consts::PI).sqrt();

        self.converged = x.iter().all(|value| value.is_finite()) && error_probability.is_finite();
        self.error_threshold = 0;
        if self.converged && self.valley as f64 > x[2] && x[2] > 2.0 {
            self.valley = round(x[2] / 2.0) as usize;
        }

        if self.converged {
            let posterior = e_step(&x, error_probability, good_cov.len())?;
            self.converged = false;
            for (i, &probability) in posterior.iter().enumerate() {
                if probability > self.strong_probability_threshold {
                    self.low_threshold = (i + 1).min(self.valley);
                } else if probability < self.probability_threshold {
                    self.error_threshold = (i + 1).max(self.valley);
                    self.converged = true;
                    break;
                }
            }
        }

        if self.converged {
            let valley = self.valley as f64;
            self.error_threshold = if valley < self.mean_coverage {
                (self.valley + (self.mean_coverage - valley) as usize / 2).min(self.error_threshold)
            } else {
                self.valley
            };
        } else {
            self.error_threshold = self.valley;
            self.low_threshold = 1;
        }

        let usable_cov = good_cov
            .get(self.error_threshold.wrapping_sub(1)..)
            .unwrap_or_default();
        self.genome_size = usable_cov
            .iter()
            .fold(0usize, |total, &count| total.wrapping_add(count))
            / 2;
        Ok(())
    }
}
