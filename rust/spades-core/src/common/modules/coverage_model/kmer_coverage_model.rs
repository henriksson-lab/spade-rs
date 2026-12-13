// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use spades_coverage_math::{
    boost_math::{skew_normal_pdf, zeta},
    nlopt::{NelderMead, OptimizeError, nldrmd_minimize},
};

use crate::common::math::smooth::{SmoothEndRule, smooth_3rs3r};
use crate::common::math::xmath::round;

const MAX_COPY: usize = 10;
const EM_DIMENSION: usize = 6;
const ERROR_PROBABILITY_TOLERANCE: f64 = 1e-8;
struct Optimizer(NelderMead<EM_DIMENSION>);

impl Optimizer {
    fn new() -> Self {
        Self(NelderMead {
            xtol_rel: 1e-8,
            ftol_rel: 1e-8,
            ..NelderMead::default()
        })
    }

    fn maximize(
        &mut self,
        point: &mut [f64; EM_DIMENSION],
        coverage: &[usize],
        posterior: &[f64],
        max_eval: Option<i32>,
    ) -> io::Result<()> {
        self.0.maxeval = max_eval.unwrap_or(0).max(0) as usize;
        nldrmd_minimize(point, &self.0, |x| {
            cov_model_log_like_em_callback(x, coverage, posterior).map(|value| -value)
        })
        .map_err(|error| match error {
            OptimizeError::Objective(error) => error,
            _ => io::Error::other(error),
        })?;
        Ok(())
    }
}

fn invalid_distribution() -> io::Error {
    io::Error::other("could not evaluate the coverage model distribution")
}

struct ErrorCoverage {
    scale: f64,
    shape: f64,
    exponent: f64,
    previous_boundary: Option<(usize, f64)>,
}

impl ErrorCoverage {
    fn new(scale: f64, shape: f64) -> Self {
        Self {
            scale,
            shape,
            exponent: -1.0 / shape,
            previous_boundary: None,
        }
    }

    fn boundary(&self, index: usize) -> f64 {
        (1.0 + self.shape * index as f64 / self.scale).powf(self.exponent)
    }

    fn perr(&mut self, i: usize) -> f64 {
        // The previous upper boundary is the new lower boundary only
        // for adjacent bins. The EM objective skips zero-count bins.
        let lower = match self.previous_boundary {
            Some((index, boundary)) if index == i - 1 => boundary,
            _ => self.boundary(i - 1),
        };
        let upper = self.boundary(i);
        self.previous_boundary = Some((i, upper));
        lower - upper
    }
}

struct CoverageComponent {
    probability: f64,
    location: f64,
    scale: f64,
}

struct GoodCoverage {
    components: [CoverageComponent; MAX_COPY],
    shape: f64,
}

impl GoodCoverage {
    fn new(zp: f64, mean: f64, sd: f64, shape: f64) -> Option<Self> {
        let normalization = zeta(zp + 1.0);
        if normalization.is_nan() {
            return None;
        }
        let exponent = -zp - 1.0;
        let components = std::array::from_fn(|copy| {
            let count = (copy + 1) as f64;
            CoverageComponent {
                probability: count.powf(exponent) / normalization,
                location: count * mean,
                scale: sd * count.sqrt(),
            }
        });
        Some(Self { components, shape })
    }

    fn pgood(&self, i: usize) -> Option<f64> {
        let mut result = 0.0;
        for component in &self.components {
            let density =
                skew_normal_pdf(i as f64, component.location, component.scale, self.shape);
            if density.is_nan() {
                return None;
            }
            result += component.probability * density;
        }
        Some(result)
    }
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
        let mut errors = ErrorCoverage::new(scale, shape);
        for (i, probability) in kmer_probs.iter_mut().enumerate() {
            *probability += p * errors.perr(i + 1);
        }
        if !kmer_probs.is_empty() {
            let good = GoodCoverage::new(zp, mean, sd, shape2)?;
            for (i, probability) in kmer_probs.iter_mut().enumerate() {
                *probability += (1.0 - p) * good.pgood(i + 1)?;
            }
        }

        let mut result = 0.0;
        for (&count, &probability) in self.cov.iter().zip(&kmer_probs) {
            result += count as f64 * probability.ln();
        }
        Some(-result)
    }
}

fn cov_model_log_like_em_callback(
    x: &[f64; EM_DIMENSION],
    coverage: &[usize],
    posterior: &[f64],
) -> io::Result<f64> {
    cov_model_log_like_em(x, coverage, posterior).ok_or_else(invalid_distribution)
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
    let mut errors = ErrorCoverage::new(scale, shape);
    for (i, probability) in kmer_probs.iter_mut().enumerate() {
        if cov[i] == 0 {
            continue;
        }
        *probability += posterior[i] * errors.perr(i + 1).ln();
    }

    let good = GoodCoverage::new(zp, mean, sd, shape2)?;
    for (i, probability) in kmer_probs.iter_mut().enumerate() {
        if cov[i] == 0 {
            continue;
        }
        let mut value = good.pgood(i + 1)?.ln();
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
    if count == 0 {
        return Ok(Vec::new());
    }
    let good = GoodCoverage::new(zp, mean, sd, shape2).ok_or_else(invalid_distribution)?;
    let mut errors = ErrorCoverage::new(scale, shape);
    let mut posterior = Vec::with_capacity(count);
    for i in 0..count {
        let error = p * errors.perr(i + 1);
        let signal = good.pgood(i + 1).ok_or_else(invalid_distribution)?;
        let value = error / (error + (1.0 - p) * signal);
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
        let mut iteration: i32 = 1;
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
            let max_evaluations = (!last_iteration).then(|| (5 * EM_DIMENSION as i32) * iteration);
            Optimizer::new().maximize(&mut x, good_cov, &posterior, max_evaluations)?;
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
