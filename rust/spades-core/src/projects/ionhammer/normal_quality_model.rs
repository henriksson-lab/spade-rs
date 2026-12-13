// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{f64::consts::PI, ops::AddAssign, thread};

use super::config_struct::HammerConfig;
use super::hkmer::HKmer;
use super::kmer_data::{KmerData, KmerStat};
use super::quality_thresholds_estimator::SimpleTwoClassClustering;
use super::thread_utils::ParallelStatisticsCalcer;

#[derive(Clone, Copy, Debug)]
pub struct QualityTransform {
    pub bias: f64,
}

impl QualityTransform {
    pub fn new(bias: f64) -> Self {
        Self { bias }
    }

    pub fn apply(self, quality: f64, count: f64) -> f64 {
        // The native transform uses a fixed denominator offset.
        quality / (count + 60.0)
    }
}

impl Default for QualityTransform {
    fn default() -> Self {
        Self::new(60.0)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct NormalDistribution {
    mean: f64,
    sigma_sqr: f64,
}

impl NormalDistribution {
    pub fn new(mean: f64, sigma_sqr: f64) -> Self {
        Self { mean, sigma_sqr }
    }

    pub fn get_mean(self) -> f64 {
        self.mean
    }

    pub fn get_sigma_sqr(self) -> f64 {
        self.sigma_sqr
    }

    pub fn log_likelihood(self, x: f64) -> f64 {
        -0.5 * ((x - self.mean) * (x - self.mean) / self.sigma_sqr
            + (2.0 * PI * self.sigma_sqr).ln())
    }

    pub fn log_likelihood_from_stats(self, sum: f64, sum2: f64, weight: f64) -> f64 {
        -0.5 * ((sum2 - 2.0 * sum * self.mean + weight * self.mean * self.mean) / self.sigma_sqr
            + weight * (2.0 * PI * self.sigma_sqr).ln())
    }

    pub fn from_stats(sum: f64, sum2: f64, weight: f64) -> Self {
        let mean = sum / weight;
        let var = sum2 / weight - mean * mean;
        Self::new(mean, var)
    }
}

impl Default for NormalDistribution {
    fn default() -> Self {
        Self::new(0.0, 1.0)
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct NormalMixture {
    first: NormalDistribution,
    second: NormalDistribution,
    first_weight: f64,
}

impl NormalMixture {
    pub fn new(first: NormalDistribution, second: NormalDistribution, first_weight: f64) -> Self {
        Self {
            first,
            second,
            first_weight,
        }
    }

    pub fn get_first(&self) -> &NormalDistribution {
        &self.first
    }

    pub fn get_second(&self) -> &NormalDistribution {
        &self.second
    }

    pub fn get_first_weight(&self) -> f64 {
        self.first_weight
    }

    pub fn log_likelihood(&self, x: f64) -> f64 {
        (self.first_weight * self.first.log_likelihood(x).exp()
            + (1.0 - self.first_weight) * self.second.log_likelihood(x).exp())
        .ln()
    }

    pub fn first_component_posterior(&self, x: f64) -> f64 {
        let first_ll = self.first.log_likelihood(x) + self.first_weight.ln();
        let second_ll = self.second.log_likelihood(x) + (1.0 - self.first_weight).ln();
        let exp_diff = (second_ll - first_ll).exp();
        if exp_diff.is_finite() {
            -(1.0 + exp_diff).ln()
        } else {
            first_ll - second_ll
        }
    }
}

#[derive(Clone, Debug)]
pub struct Binarizer {
    borders: Vec<f64>,
}

impl Binarizer {
    pub fn new(borders: Vec<f64>) -> Self {
        Self { borders }
    }

    pub fn get_bin(&self, value: f64) -> usize {
        self.borders
            .iter()
            .take_while(|&&border| value > border)
            .count()
    }

    pub fn get_bin_count(&self) -> usize {
        self.borders.len() + 1
    }

    pub fn get_border(&self, bin: usize) -> f64 {
        if bin == 0 || self.borders.is_empty() {
            0.0
        } else {
            self.borders[(bin - 1).min(self.borders.len() - 1)]
        }
    }
}

impl Default for Binarizer {
    fn default() -> Self {
        Self::new((17..30).map(f64::from).collect())
    }
}

#[derive(Clone, Debug, Default)]
pub struct NormalClusterModel {
    mixtures: Vec<NormalMixture>,
    binarizer: Binarizer,
    median_qualities: Vec<f64>,
    transform: QualityTransform,
    lower_quality_threshold: f64,
}

impl NormalClusterModel {
    const LEFT_LIKELIHOODS: [f64; 8] = [-9.98, -4.95, -3.95, -3.5, -3.0, -2.5, -2.2, -2.0];
    const EQUAL_LIKELIHOODS: [f64; 8] = [-0.001, -0.001, -0.019, -0.05, -0.07, -0.15, -0.2, -0.25];
    const RIGHT_LIKELIHOODS: [f64; 8] = [-5.99, -5.95, -5.0, -4.35, -3.8, -3.0, -2.8, -2.5];

    pub fn new(
        mixtures: Vec<NormalMixture>,
        binarizer: Binarizer,
        median_qualities: Vec<f64>,
        transform: QualityTransform,
        config: &HammerConfig,
    ) -> Self {
        Self {
            mixtures,
            binarizer,
            median_qualities,
            transform,
            lower_quality_threshold: f64::from(config.noise_filter_count_threshold),
        }
    }

    pub fn need_subcluster(&self, stat: &KmerStat) -> bool {
        stat.count > 15 && self.genomic_log_likelihood(stat) > -0.0001
    }

    pub fn stat_transform(&self, stat: &KmerStat) -> f64 {
        self.transform
            .apply(f64::from(stat.qual), f64::from(stat.count))
    }

    pub fn genomic_log_likelihood(&self, stat: &KmerStat) -> f64 {
        let bin = self
            .binarizer
            .get_bin(Self::get_kmer_bin_idx(&stat.kmer) as f64);
        self.genomic_log_likelihood_in_bin(bin, f64::from(stat.qual), f64::from(stat.count))
    }

    pub fn is_high_quality(&self, stat: &KmerStat) -> bool {
        let bin = self
            .binarizer
            .get_bin(Self::get_kmer_bin_idx(&stat.kmer) as f64);
        self.stat_transform(stat) <= self.median_qualities[bin]
    }

    pub fn genomic_log_likelihood_in_bin(&self, bin: usize, quality: f64, count: f64) -> f64 {
        if count <= self.lower_quality_threshold {
            return -1e5;
        }
        let x = self.transform.apply(quality, count);
        self.mixtures[bin].first_component_posterior(x)
    }

    pub fn get_kmer_bin_idx(kmer: &HKmer) -> usize {
        if kmer.size() > 21 {
            1 + kmer.max_run_length()
        } else {
            0
        }
    }

    pub fn error_log_likelihood(from: i32, to: i32) -> f64 {
        let diff = f64::from(from.abs_diff(to));
        let from = from.max(0) - 1;
        let index = from.clamp(0, Self::EQUAL_LIKELIHOODS.len() as i32 - 1) as usize;
        if diff == 0.0 {
            Self::EQUAL_LIKELIHOODS[index]
        } else if from > to {
            Self::LEFT_LIKELIHOODS[index] * diff
        } else {
            Self::RIGHT_LIKELIHOODS[index] * diff
        }
    }
}

#[derive(Default)]
struct Stats {
    sum_left: f64,
    sum2_left: f64,
    weight_left: f64,
    sum_right: f64,
    sum2_right: f64,
}

impl AddAssign<&Self> for Stats {
    fn add_assign(&mut self, other: &Self) {
        self.sum_left += other.sum_left;
        self.sum2_left += other.sum2_left;
        self.sum_right += other.sum_right;
        self.sum2_right += other.sum2_right;
        self.weight_left += other.weight_left;
    }
}

pub struct NormalMixtureEstimator {
    num_threads: usize,
    max_iterations: usize,
    calc_likelihoods: bool,
}

impl NormalMixtureEstimator {
    pub fn new(num_threads: usize, max_iterations: usize, calc_likelihoods: bool) -> Self {
        Self {
            num_threads: num_threads.max(1),
            max_iterations,
            calc_likelihoods,
        }
    }

    fn build_priors(&self, observations: &[f64]) -> Vec<f64> {
        let threshold = SimpleTwoClassClustering::simple_threshold_estimation(observations).split;
        let mut priors = vec![0.0; observations.len()];
        assign_by_index(&mut priors, self.num_threads, |i| {
            f64::from(u8::from(observations[i] <= threshold))
        });
        priors
    }

    pub fn estimate(&self, observations: &mut [f64]) -> NormalMixture {
        if observations.is_empty() {
            return NormalMixture::default();
        }
        observations.sort_unstable_by(f64::total_cmp);

        let mut priors = self.build_priors(observations);
        let mut mixture = NormalMixture::default();
        let calcer = ParallelStatisticsCalcer::new(self.num_threads);

        for iter in 0..self.max_iterations {
            let stats = calcer.calculate(observations.len(), Stats::default, |stat, k| {
                let x = observations[k];
                let w = priors[k];
                stat.sum2_left += w * x * x;
                stat.sum_left += w * x;
                stat.weight_left += w;
                stat.sum2_right += (1.0 - w) * x * x;
                stat.sum_right += (1.0 - w) * x;
            });
            let right_weight = observations.len() as f64 - stats.weight_left;
            mixture = NormalMixture::new(
                NormalDistribution::from_stats(stats.sum_left, stats.sum2_left, stats.weight_left),
                NormalDistribution::from_stats(stats.sum_right, stats.sum2_right, right_weight),
                stats.weight_left / observations.len() as f64,
            );

            assign_by_index(&mut priors, self.num_threads, |i| {
                mixture.first_component_posterior(observations[i]).exp()
            });
            if self.calc_likelihoods {
                let ll: f64 = observations
                    .iter()
                    .map(|&x| mixture.log_likelihood(x))
                    .sum();
                eprintln!("LogLikelihood: {ll}");
            }
            if iter == 0 || iter == self.max_iterations - 1 {
                let ll_first = mixture.get_first().log_likelihood_from_stats(
                    stats.sum_left,
                    stats.sum2_left,
                    stats.weight_left,
                );
                let ll_second = mixture.get_second().log_likelihood_from_stats(
                    stats.sum_right,
                    stats.sum2_right,
                    right_weight,
                );
                eprintln!("Likelihood first: {ll_first}");
                eprintln!("Likelihood second: {ll_second}");
                eprintln!("First weights: {}", mixture.get_first_weight());
            }
        }
        mixture
    }
}

pub struct ModelEstimator<'a> {
    data: &'a KmerData,
    config: &'a HammerConfig,
    num_threads: usize,
    max_iterations: usize,
    calc_likelihoods: bool,
}

impl<'a> ModelEstimator<'a> {
    pub fn new(
        data: &'a KmerData,
        config: &'a HammerConfig,
        num_threads: usize,
        max_iterations: usize,
        calc_likelihoods: bool,
    ) -> Self {
        Self {
            data,
            config,
            num_threads: num_threads.max(1),
            max_iterations,
            calc_likelihoods,
        }
    }

    pub fn estimate(&self, clusters: &[Vec<usize>]) -> NormalClusterModel {
        const SAMPLE_MAX_THRESHOLD: usize = 1_000_000_000;
        const MIN_SAMPLE_SIZE: usize = 10_000;

        let transform = QualityTransform::default();
        let mut centers = vec![0; clusters.len()];
        assign_by_index(&mut centers, self.num_threads, |i| {
            let cluster = &clusters[i];
            let mut best = cluster[0];
            let mut best_qual = transform.apply(
                f64::from(self.data[best].qual),
                f64::from(self.data[best].count),
            );
            for &idx in cluster {
                let stat = &self.data[idx];
                let quality = transform.apply(f64::from(stat.qual), f64::from(stat.count));
                if quality < best_qual
                    || (quality == best_qual && stat.kmer.size() < self.data[best].kmer.size())
                {
                    best_qual = quality;
                    best = idx;
                }
            }
            best
        });

        let mut qualities = Vec::with_capacity(16);
        qualities.push(Vec::new());
        for center in centers {
            let stat = &self.data[center];
            if f64::from(stat.count) <= f64::from(self.config.noise_filter_count_threshold) {
                continue;
            }
            let bin = NormalClusterModel::get_kmer_bin_idx(&stat.kmer);
            if bin >= qualities.len() {
                qualities.resize_with(bin + 1, Vec::new);
            }
            if qualities[bin].len() <= SAMPLE_MAX_THRESHOLD {
                qualities[bin].push(transform.apply(f64::from(stat.qual), f64::from(stat.count)));
            }
        }

        let mut models = Vec::new();
        let mut borders = Vec::new();
        let mut median_qualities = Vec::new();
        let mut total_count: usize = qualities.iter().map(Vec::len).sum();
        debug_assert!(qualities.get(1).is_none_or(Vec::is_empty));
        let estimator = NormalMixtureEstimator::new(
            self.num_threads,
            self.max_iterations,
            self.calc_likelihoods,
        );

        let model = estimator.estimate(&mut qualities[0]);
        let median_quality = self.find_high_quality_threshold(&qualities[0], &model);
        eprintln!("For kmer length <= 21");
        print_model_estimate(&model, median_quality, qualities[0].len());
        models.push(model);
        median_qualities.push(median_quality);
        borders.push(0.0);
        total_count -= qualities[0].len();

        let len_limit = qualities.len().saturating_sub(1).min(7);
        for max_run_len in 2..len_limit {
            if total_count < MIN_SAMPLE_SIZE {
                break;
            }

            let bin = max_run_len + 1;
            let mut bin_qualities = std::mem::take(&mut qualities[bin]);
            total_count = total_count.wrapping_sub(bin_qualities.len());

            if bin_qualities.len() < MIN_SAMPLE_SIZE {
                if let Some(next_bin) = qualities.get_mut(bin + 1) {
                    next_bin.append(&mut bin_qualities);
                }
                continue;
            }

            let model = estimator.estimate(&mut bin_qualities);
            let median_quality = self.find_high_quality_threshold(&bin_qualities, &model);
            eprintln!("For max run length >= {max_run_len}");
            print_model_estimate(&model, median_quality, bin_qualities.len());
            median_qualities.push(median_quality);
            models.push(model);
            borders.push(bin as f64);
        }
        borders.pop();

        NormalClusterModel::new(
            models,
            Binarizer::new(borders),
            median_qualities,
            transform,
            self.config,
        )
    }

    pub fn find_high_quality_threshold(&self, bin_quality: &[f64], model: &NormalMixture) -> f64 {
        let mut good_samples = Vec::with_capacity(bin_quality.len());
        for &quality in bin_quality {
            if model.first_component_posterior(quality) > -0.69 {
                good_samples.push(quality);
            }
        }
        if good_samples.is_empty() {
            return f64::NEG_INFINITY;
        }

        let quantile = ((good_samples.len() as f64 * self.config.dist_one_subcluster_alpha)
            as usize)
            .min(good_samples.len() - 1);
        *good_samples
            .select_nth_unstable_by(quantile, f64::total_cmp)
            .1
    }
}

fn assign_by_index<T: Send>(
    values: &mut [T],
    num_threads: usize,
    calculate: impl Fn(usize) -> T + Sync,
) {
    let chunk_size = values.len().div_ceil(num_threads).max(1);
    thread::scope(|scope| {
        for (i, chunk) in values.chunks_mut(chunk_size).enumerate() {
            let calculate = &calculate;
            scope.spawn(move || {
                let start = i * chunk_size;
                for (offset, value) in chunk.iter_mut().enumerate() {
                    *value = calculate(start + offset);
                }
            });
        }
    });
}

fn print_model_estimate(model: &NormalMixture, median_quality: f64, sample_size: usize) {
    eprintln!("Median quality {median_quality}");
    eprintln!("Sample size {sample_size}");
    eprintln!(
        "Genomic dist: {} {}",
        model.get_first().get_mean(),
        model.get_first().get_sigma_sqr()
    );
    eprintln!(
        "NonGenomic dist: {} {}",
        model.get_second().get_mean(),
        model.get_second().get_sigma_sqr()
    );
}
