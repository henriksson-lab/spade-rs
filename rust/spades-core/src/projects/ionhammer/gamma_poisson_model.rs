// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{ops::AddAssign, sync::OnceLock, thread};

use super::hkmer::HKmer;
use super::kmer_data::{KmerData, KmerStat};
use super::math::{digamma, gamma_q, ibeta, ibeta_inva, lgamma, trigamma};
use super::thread_utils::{AddStatistic, AdditiveStatisticsCalcer, ParallelStatisticsCalcer};

#[derive(Clone, Copy, Debug, Default)]
pub struct QualFunc {
    pub alpha: f64,
    pub beta: f64,
}

impl QualFunc {
    pub fn apply(self, x: f64) -> f64 {
        self.alpha * x + self.beta
    }

    pub fn genomic_log_likelihood(self, x: f64) -> f64 {
        let value = self.apply(x);
        let exp_point = value.exp();
        value
            - if exp_point.is_finite() {
                (1.0 + exp_point).ln()
            } else {
                value
            }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GammaDistribution {
    shape: f64,
    rate: f64,
    log_gamma_at_shape: f64,
}

impl GammaDistribution {
    pub fn new(shape: f64, rate: f64) -> Self {
        Self {
            shape,
            rate,
            log_gamma_at_shape: lgamma(shape),
        }
    }

    pub fn get_shape(self) -> f64 {
        self.shape
    }

    pub fn get_rate(self) -> f64 {
        self.rate
    }

    pub fn log_gamma_at_shape(self) -> f64 {
        self.log_gamma_at_shape
    }
}

impl Default for GammaDistribution {
    fn default() -> Self {
        Self::new(1.0, 1.0)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GammaMixture {
    first: GammaDistribution,
    second: GammaDistribution,
    first_weight: f64,
}

impl GammaMixture {
    pub fn new(first: GammaDistribution, second: GammaDistribution, first_weight: f64) -> Self {
        Self {
            first,
            second,
            first_weight,
        }
    }

    pub fn get_first(&self) -> &GammaDistribution {
        &self.first
    }

    pub fn get_second(&self) -> &GammaDistribution {
        &self.second
    }

    pub fn get_first_weight(&self) -> f64 {
        self.first_weight
    }
}

impl Default for GammaMixture {
    fn default() -> Self {
        Self::new(
            GammaDistribution::default(),
            GammaDistribution::default(),
            -1.0,
        )
    }
}

#[derive(Clone, Debug)]
pub struct PoissonGammaDistribution {
    prior: GammaDistribution,
}

impl PoissonGammaDistribution {
    pub fn new(prior: GammaDistribution) -> Self {
        Self { prior }
    }

    fn int_log_gamma(count: usize) -> f64 {
        const CACHE_SIZE: usize = 100_000;
        static LOG_GAMMA_INTEGER_CACHE: OnceLock<Box<[f64]>> = OnceLock::new();
        if count < CACHE_SIZE {
            LOG_GAMMA_INTEGER_CACHE
                .get_or_init(|| (0..CACHE_SIZE).map(|i| lgamma(i as f64 + 1.0)).collect())[count]
        } else {
            lgamma(count as f64 + 1.0)
        }
    }

    pub fn partial_log_likelihood(&self, count: usize) -> f64 {
        let a = self.prior.get_shape();
        let b = self.prior.get_rate();
        a * b.ln() - (a + count as f64) * (b + 1.0).ln()
            + (lgamma(a + count as f64) - self.prior.log_gamma_at_shape())
    }

    pub fn log_likelihood(&self, count: usize) -> f64 {
        let a = self.prior.get_shape();
        let b = self.prior.get_rate();
        a * b.ln() - (a + count as f64) * (b + 1.0).ln()
            + (lgamma(a + count as f64)
                - Self::int_log_gamma(count)
                - self.prior.log_gamma_at_shape())
    }

    pub fn quantile(&self, p: f64) -> f64 {
        ibeta_inva(
            self.prior.get_shape(),
            1.0 / (1.0 + self.prior.get_rate()),
            1.0 - p,
        )
    }

    pub fn cumulative(&self, count: usize) -> f64 {
        1.0 - ibeta(
            count as f64 + 1.0,
            self.prior.get_shape(),
            1.0 / (1.0 + self.prior.get_rate()),
        )
    }
}

pub const RUN_SIZE_LIMIT: usize = 8;

#[derive(Clone, Debug)]
pub struct ParametricClusterModel {
    prior: GammaMixture,
    qual_func: QualFunc,
    count_threshold: f64,
    alphas: [f64; RUN_SIZE_LIMIT],
}

impl ParametricClusterModel {
    pub fn new(
        prior: GammaMixture,
        qual_func: QualFunc,
        count_threshold: f64,
        alphas: [f64; RUN_SIZE_LIMIT],
    ) -> Self {
        for (size, alpha) in alphas.iter().enumerate() {
            eprintln!("Run length {size} estimated error rate {alpha}");
        }
        Self {
            prior,
            qual_func,
            count_threshold,
            alphas,
        }
    }

    pub fn error_rate(&self, run_size: usize) -> f64 {
        let index = run_size.saturating_sub(1).min(RUN_SIZE_LIMIT - 1);
        self.alphas[index] * if run_size == 0 { 0.5 } else { 1.0 }
    }

    pub fn expected_error_rate(&self, from: &HKmer, to: &HKmer) -> f64 {
        let log_rate: f64 = from
            .iter()
            .zip(to.iter())
            .map(|(from, to)| {
                f64::from(from.len().abs_diff(to.len()))
                    * self.error_rate(usize::from(from.len())).ln()
            })
            .sum();
        log_rate.exp()
    }

    pub fn quality_log_prior(&self, qual: f64) -> f64 {
        self.qual_func
            .genomic_log_likelihood(qual)
            .clamp(-1000.0, -1e-10)
    }

    pub fn need_subcluster(&self, stat: &KmerStat) -> bool {
        self.qual_func.genomic_log_likelihood(f64::from(stat.qual)) > -0.1
            && f64::from(stat.count) >= self.count_threshold
    }

    pub fn genomic_prior(&self) -> &GammaDistribution {
        self.prior.get_first()
    }

    pub fn noise_prior(&self) -> &GammaDistribution {
        self.prior.get_second()
    }

    pub fn generate_log_likelihood(&self, expected_noise_count: f64, noise_count: usize) -> f64 {
        let prior = self.noise_prior();
        let posterior = GammaDistribution::new(
            prior.get_shape() + expected_noise_count,
            prior.get_rate() + 1.0,
        );
        PoissonGammaDistribution::new(posterior).log_likelihood(noise_count)
    }

    pub fn genomic_log_likelihood(&self, count: usize) -> f64 {
        let prior = self.genomic_prior();
        let a = prior.get_shape();
        let b = prior.get_rate();
        a * b.ln() - (a + count as f64) * (b + 1.0).ln()
            + (lgamma(a + count as f64) - prior.log_gamma_at_shape() - lgamma(count as f64 + 1.0))
    }
}

impl Default for ParametricClusterModel {
    fn default() -> Self {
        Self {
            prior: GammaMixture::default(),
            qual_func: QualFunc::default(),
            count_threshold: 100_000.0,
            alphas: [0.0; RUN_SIZE_LIMIT],
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct ClusterSufficientStat {
    count: f64,
    quality: f64,
    genomic_class_prob: f64,
}

#[derive(Clone, Copy, Debug)]
struct QualityStat {
    quality: f64,
    class: f64,
}

struct RunErrorStats<'a> {
    data: &'a KmerData,
    error_counts: [f64; RUN_SIZE_LIMIT],
    total_count: [f64; RUN_SIZE_LIMIT],
}

impl<'a> RunErrorStats<'a> {
    fn new(data: &'a KmerData) -> Self {
        Self {
            data,
            error_counts: [0.0; RUN_SIZE_LIMIT],
            total_count: [0.0; RUN_SIZE_LIMIT],
        }
    }

    fn estimate_alphas(&self, prior_size: usize) -> [f64; RUN_SIZE_LIMIT] {
        let priors = [0.002, 0.004, 0.01, 0.02, 0.035, 0.05, 0.09, 0.11];
        let mut alphas = std::array::from_fn(|i| {
            (self.error_counts[i] + priors[i] * prior_size as f64)
                / (self.total_count[i] + prior_size as f64)
        });
        alphas[0] *= 2.0;
        alphas
    }

    fn add(&mut self, indices: &[usize], center_idx: usize) {
        let center = &self.data[center_idx].kmer;
        for &idx in indices {
            if idx == center_idx {
                continue;
            }

            let err_kmer_count = f64::from(self.data[idx].count);
            let err_kmer = &self.data[idx].kmer;
            for (center_run, err_run) in center.iter().zip(err_kmer.iter()) {
                let len = usize::from(center_run.len());
                if (1..=RUN_SIZE_LIMIT).contains(&len) {
                    self.total_count[len - 1] += err_kmer_count;
                    if center_run.len() != err_run.len() {
                        self.error_counts[len - 1] += err_kmer_count;
                    }
                }
            }
        }
        for center_run in center.iter() {
            let len = usize::from(center_run.len());
            if (1..=RUN_SIZE_LIMIT).contains(&len) {
                self.total_count[len - 1] += f64::from(self.data[center_idx].count);
            }
        }
    }
}

impl AddAssign<&Self> for RunErrorStats<'_> {
    fn add_assign(&mut self, other: &Self) {
        for i in 0..RUN_SIZE_LIMIT {
            self.error_counts[i] += other.error_counts[i];
            self.total_count[i] += other.total_count[i];
        }
    }
}

#[derive(Clone, Debug, Default)]
struct CountsStat<const WEIGHTED: bool> {
    count: f64,
    count2: f64,
    weight: f64,
}

impl<const WEIGHTED: bool> AddStatistic<ClusterSufficientStat> for CountsStat<WEIGHTED> {
    fn add(&mut self, stat: &ClusterSufficientStat) {
        let weight = if WEIGHTED {
            stat.genomic_class_prob
        } else {
            1.0
        };
        self.count += weight * stat.count;
        self.count2 += weight * stat.count * stat.count;
        self.weight += weight;
    }
}

impl<const WEIGHTED: bool> AddAssign<&Self> for CountsStat<WEIGHTED> {
    fn add_assign(&mut self, other: &Self) {
        self.count += other.count;
        self.count2 += other.count2;
        self.weight += other.weight;
    }
}

struct LogGammaStat {
    genomic_shape: f64,
    non_genomic_shape: f64,
    genomic_log_gamma_sum: f64,
    non_genomic_log_gamma_sum: f64,
}

impl LogGammaStat {
    fn new(genomic_shape: f64, non_genomic_shape: f64) -> Self {
        Self {
            genomic_shape,
            non_genomic_shape,
            genomic_log_gamma_sum: 0.0,
            non_genomic_log_gamma_sum: 0.0,
        }
    }
}

impl AddStatistic<ClusterSufficientStat> for LogGammaStat {
    fn add(&mut self, stat: &ClusterSufficientStat) {
        self.genomic_log_gamma_sum +=
            stat.genomic_class_prob * lgamma(stat.count + self.genomic_shape);
        self.non_genomic_log_gamma_sum +=
            (1.0 - stat.genomic_class_prob) * lgamma(stat.count + self.non_genomic_shape);
    }
}

impl AddAssign<&Self> for LogGammaStat {
    fn add_assign(&mut self, other: &Self) {
        self.genomic_log_gamma_sum += other.genomic_log_gamma_sum;
        self.non_genomic_log_gamma_sum += other.non_genomic_log_gamma_sum;
    }
}

#[derive(Default)]
struct QualityLogitLinearRegressionPoint {
    func: QualFunc,
    likelihood: f64,
    der_alpha: f64,
    der_beta: f64,
    der2_alpha: f64,
    der2_beta: f64,
    der2_alpha_beta: f64,
}

impl QualityLogitLinearRegressionPoint {
    fn new(func: QualFunc) -> Self {
        Self {
            func,
            ..Self::default()
        }
    }

    fn add_observation(&mut self, first_class_prob: f64, qual: f64) {
        let value = self.func.apply(qual);
        let exp_point = value.exp();
        let p = if exp_point.is_finite() {
            exp_point / (1.0 + exp_point)
        } else {
            1.0
        };

        self.der_alpha += (first_class_prob - p) * qual;
        self.der_beta += first_class_prob - p;
        self.der2_alpha -= (qual * qual) * p * (1.0 - p);
        self.der2_beta -= p * (1.0 - p);
        self.der2_alpha_beta -= qual * p * (1.0 - p);

        self.likelihood += first_class_prob * value
            - if exp_point.is_finite() {
                (1.0 + exp_point).ln()
            } else {
                value
            };
    }
}

impl AddStatistic<ClusterSufficientStat> for QualityLogitLinearRegressionPoint {
    fn add(&mut self, stat: &ClusterSufficientStat) {
        self.add_observation(stat.genomic_class_prob, stat.quality);
    }
}

impl AddStatistic<QualityStat> for QualityLogitLinearRegressionPoint {
    fn add(&mut self, stat: &QualityStat) {
        self.add_observation(stat.class, stat.quality);
    }
}

impl AddAssign<&Self> for QualityLogitLinearRegressionPoint {
    fn add_assign(&mut self, other: &Self) {
        self.likelihood += other.likelihood;
        self.der_alpha += other.der_alpha;
        self.der_beta += other.der_beta;
        self.der2_alpha += other.der2_alpha;
        self.der2_beta += other.der2_beta;
        self.der2_alpha_beta += other.der2_alpha_beta;
    }
}

#[derive(Default)]
struct GammaDerivativesStats {
    first_class_shift: f64,
    second_class_shift: f64,
    digamma_sum_first: f64,
    trigamma_sum_first: f64,
    digamma_sum_second: f64,
    trigamma_sum_second: f64,
}

impl GammaDerivativesStats {
    fn new(first_class_shift: f64, second_class_shift: f64) -> Self {
        Self {
            first_class_shift,
            second_class_shift,
            ..Self::default()
        }
    }
}

impl AddStatistic<ClusterSufficientStat> for GammaDerivativesStats {
    fn add(&mut self, stat: &ClusterSufficientStat) {
        let p = stat.genomic_class_prob;
        if p > 1e-3 {
            self.digamma_sum_first += p * digamma(stat.count + self.first_class_shift);
            self.trigamma_sum_first += p * trigamma(stat.count + self.first_class_shift);
        }
        if p < 1.0 - 1e-3 {
            self.digamma_sum_second += (1.0 - p) * digamma(stat.count + self.second_class_shift);
            self.trigamma_sum_second += (1.0 - p) * trigamma(stat.count + self.second_class_shift);
        }
    }
}

impl AddAssign<&Self> for GammaDerivativesStats {
    fn add_assign(&mut self, other: &Self) {
        self.digamma_sum_first += other.digamma_sum_first;
        self.trigamma_sum_first += other.trigamma_sum_first;
        self.digamma_sum_second += other.digamma_sum_second;
        self.trigamma_sum_second += other.trigamma_sum_second;
    }
}

struct Direction {
    direction: f64,
    gradient_norm: f64,
    mu: f64,
}

pub struct ClusterModelEstimator<'a> {
    data: &'a KmerData,
    threshold: f64,
    num_threads: usize,
    max_iterations: usize,
    calc_likelihood: bool,
}

impl<'a> ClusterModelEstimator<'a> {
    pub fn new(
        data: &'a KmerData,
        threshold: f64,
        num_threads: usize,
        max_iterations: usize,
        calc_likelihood: bool,
    ) -> Self {
        Self {
            data,
            threshold,
            num_threads: num_threads.max(1),
            max_iterations,
            calc_likelihood,
        }
    }

    fn expectation(
        &self,
        first: &PoissonGammaDistribution,
        second: &PoissonGammaDistribution,
        qual_func: QualFunc,
        center: &mut ClusterSufficientStat,
    ) {
        let log_prior = qual_func.genomic_log_likelihood(center.quality)
            + gamma_q(center.count, self.threshold).ln();
        let first_ll = first.partial_log_likelihood(center.count as usize) + log_prior;
        let probability = 1.0 - log_prior.exp();
        let probability = if probability < 1e-20 {
            1e-20
        } else {
            probability
        };
        let second_ll = second.partial_log_likelihood(center.count as usize) + probability.ln();
        center.genomic_class_prob = 1.0 / (1.0 + (second_ll - first_ll).exp());
    }

    fn quality_expectation(qual_func: QualFunc, center: &mut ClusterSufficientStat) {
        center.genomic_class_prob = qual_func.genomic_log_likelihood(center.quality).exp();
    }

    fn create(&self, center_idx: usize) -> ClusterSufficientStat {
        let center = &self.data[center_idx];
        let count = f64::from(center.count);
        ClusterSufficientStat {
            count,
            quality: f64::from(center.qual),
            genomic_class_prob: if count > 0.0 {
                gamma_q(count, self.threshold)
            } else {
                0.0
            },
        }
    }

    fn create_sufficient_stats(&self, cluster_centers: &[usize]) -> Vec<ClusterSufficientStat> {
        cluster_centers
            .iter()
            .map(|&index| self.create(index))
            .filter(|stat| stat.count > 0.0)
            .collect()
    }

    fn create_quality_stats(&self, clusters: &[Vec<usize>], centers: &[usize]) -> Vec<QualityStat> {
        let mut qualities = Vec::with_capacity(centers.len());
        for (cluster, &center_idx) in clusters.iter().zip(centers) {
            let center = &self.data[center_idx];
            if f64::from(center.count) >= self.threshold {
                for &idx in cluster {
                    if idx != center_idx {
                        qualities.push(QualityStat {
                            quality: f64::from(self.data[idx].qual),
                            class: 0.0,
                        });
                    }
                }
                qualities.push(QualityStat {
                    quality: f64::from(center.qual),
                    class: 1.0,
                });
            }
        }
        qualities
    }

    fn update_quality(current: QualFunc, stats: &QualityLogitLinearRegressionPoint) -> QualFunc {
        let dera = stats.der_alpha;
        let derb = stats.der_beta;
        let daa = stats.der2_alpha + 1e-3;
        let dbb = stats.der2_beta + 1e-3;
        let dab = stats.der2_alpha_beta;
        let det = daa * dbb - dab * dab;
        let step_alpha = (dbb * dera - dab * derb) / det;
        let step_beta = (daa * derb - dab * dera) / det;

        eprintln!("Quality estimation iteration gradient: {dera} {derb}");
        eprintln!("Quality estimation likelihood: {}", stats.likelihood);
        QualFunc {
            alpha: current.alpha - step_alpha,
            beta: current.beta - step_beta,
        }
    }

    fn move_direction(
        shape: f64,
        weighted_sum: f64,
        weight: f64,
        digamma_sum: f64,
        trigamma_sum: f64,
        regularizer: f64,
    ) -> Direction {
        let mu = weight / weighted_sum;
        let digamma_at_shape = digamma(shape);
        let trigamma_at_shape = trigamma(shape);
        let rate = mu * shape;
        let derivative = weight * (rate.ln() - (rate + 1.0).ln() - digamma_at_shape) + digamma_sum;
        let derivative2 =
            trigamma_sum + weight * (1.0 / shape - mu / (rate + 1.0) - trigamma_at_shape);

        Direction {
            direction: -derivative / (derivative2 + regularizer),
            gradient_norm: derivative.abs(),
            mu,
        }
    }

    fn likelihood(
        prior: GammaDistribution,
        weighted_sum: f64,
        weight: f64,
        lgamma_sum: f64,
    ) -> f64 {
        let a = prior.get_shape();
        let b = prior.get_rate();
        weight * a * (b.ln() - (b + 1.0).ln()) + weighted_sum * (b + 1.0).ln() + lgamma_sum
            - weight * prior.log_gamma_at_shape()
    }

    fn update(
        point: GammaDistribution,
        direction: &Direction,
        min_shape: f64,
    ) -> GammaDistribution {
        let shape = point.get_shape() + direction.direction;
        let shape = if shape < min_shape { min_shape } else { shape };
        GammaDistribution::new(shape, shape * direction.mu)
    }

    pub fn moment_method_estimator(sum: f64, sum2: f64, weight: f64) -> GammaDistribution {
        let mean = sum / weight;
        let var = sum2 / weight - mean * mean;
        let overdispersion = var / mean - 1.0;
        let rate = 1.0
            / if overdispersion < 1e-3 {
                1e-3
            } else {
                overdispersion
            };
        GammaDistribution::new(mean * rate, rate)
    }

    pub fn estimate(
        &self,
        clusters: &[Vec<usize>],
        cluster_centers: &[usize],
        use_em: bool,
        _sample: usize,
    ) -> ParametricClusterModel {
        assert_eq!(clusters.len(), cluster_centers.len());
        let quality_func = {
            let qual_stats = self.create_quality_stats(clusters, cluster_centers);
            let mut cursor = QualFunc {
                alpha: -1e-5,
                beta: 0.0,
            };
            let calcer = AdditiveStatisticsCalcer::new(&qual_stats, self.num_threads);
            for _ in 0..15 {
                let stats = calcer.calculate(|| QualityLogitLinearRegressionPoint::new(cursor));
                cursor = Self::update_quality(cursor, &stats);
                if stats.der_alpha.abs() + stats.der_beta.abs() < 1e-2 {
                    break;
                }
            }
            eprintln!("Quality function: {}q + {}", cursor.alpha, cursor.beta);
            cursor
        };

        let alphas = ParallelStatisticsCalcer::new(self.num_threads)
            .calculate(
                clusters.len(),
                || RunErrorStats::new(self.data),
                |stat, k| {
                    let center = cluster_centers[k];
                    if f64::from(self.data[center].count) >= self.threshold {
                        stat.add(&clusters[k], center);
                    }
                },
            )
            .estimate_alphas(100);

        let mut cluster_stats = self.create_sufficient_stats(cluster_centers);
        let total_stats = AdditiveStatisticsCalcer::new(&cluster_stats, self.num_threads)
            .calculate(CountsStat::<false>::default);

        self.for_each_sufficient_stat(&mut cluster_stats, |stat| {
            Self::quality_expectation(quality_func, stat);
        });
        let mut counts_stats = AdditiveStatisticsCalcer::new(&cluster_stats, self.num_threads)
            .calculate(CountsStat::<true>::default);

        let mut genomic_prior = Self::moment_method_estimator(
            counts_stats.count,
            counts_stats.count2,
            counts_stats.weight,
        );
        let mut non_genomic_prior = Self::moment_method_estimator(
            total_stats.count - counts_stats.count,
            total_stats.count2 - counts_stats.count2,
            total_stats.weight - counts_stats.weight,
        );

        let mut steps = 0;
        for i in 0..self.max_iterations {
            let gamma_stats = AdditiveStatisticsCalcer::new(&cluster_stats, self.num_threads)
                .calculate(|| {
                    GammaDerivativesStats::new(
                        genomic_prior.get_shape(),
                        non_genomic_prior.get_shape(),
                    )
                });

            let genomic_direction = Self::move_direction(
                genomic_prior.get_shape(),
                counts_stats.count,
                counts_stats.weight,
                gamma_stats.digamma_sum_first,
                gamma_stats.trigamma_sum_first,
                1e-4,
            );
            let non_genomic_direction = Self::move_direction(
                non_genomic_prior.get_shape(),
                total_stats.count - counts_stats.count,
                total_stats.weight - counts_stats.weight,
                gamma_stats.digamma_sum_second,
                gamma_stats.trigamma_sum_second,
                1e-4,
            );

            let gradient_norm =
                genomic_direction.gradient_norm + non_genomic_direction.gradient_norm;
            eprintln!("Iteration #{i} gradient norm {gradient_norm}");
            genomic_prior = Self::update(genomic_prior, &genomic_direction, 0.01);
            non_genomic_prior = Self::update(non_genomic_prior, &non_genomic_direction, 0.01);

            if self.calc_likelihood {
                let log_gamma_stats = AdditiveStatisticsCalcer::new(
                    &cluster_stats,
                    self.num_threads,
                )
                .calculate(|| {
                    LogGammaStat::new(genomic_prior.get_shape(), non_genomic_prior.get_shape())
                });
                eprintln!(
                    "Genomic likelihood: {}",
                    Self::likelihood(
                        genomic_prior,
                        counts_stats.count,
                        counts_stats.weight,
                        log_gamma_stats.genomic_log_gamma_sum,
                    ),
                );
                eprintln!(
                    "NonGenomic likelihood: {}",
                    Self::likelihood(
                        non_genomic_prior,
                        total_stats.count - counts_stats.count,
                        total_stats.weight - counts_stats.weight,
                        log_gamma_stats.non_genomic_log_gamma_sum,
                    ),
                );
            }
            eprintln!(
                "Genomic gamma prior estimation step: shape {} and rate {}",
                genomic_prior.get_shape(),
                genomic_prior.get_rate(),
            );
            eprintln!(
                "Nongenomic gamma prior estimation step: shape {} and rate {}",
                non_genomic_prior.get_shape(),
                non_genomic_prior.get_rate(),
            );

            let shape_diff =
                genomic_direction.direction.abs() + non_genomic_direction.direction.abs();
            if use_em {
                if shape_diff < 1e-2
                    || gradient_norm < 1e-1
                    || (steps == 5 && i < self.max_iterations.wrapping_sub(10))
                {
                    let genomic = PoissonGammaDistribution::new(genomic_prior);
                    let non_genomic = PoissonGammaDistribution::new(non_genomic_prior);
                    self.for_each_sufficient_stat(&mut cluster_stats, |stat| {
                        self.expectation(&genomic, &non_genomic, quality_func, stat);
                    });
                    counts_stats = AdditiveStatisticsCalcer::new(&cluster_stats, self.num_threads)
                        .calculate(CountsStat::<true>::default);
                    steps = 0;
                }
            } else if shape_diff < 1e-4 || gradient_norm < 1e-2 {
                break;
            }
            steps += 1;
        }

        eprintln!(
            "Genomic gamma prior estimated with shape {} and rate {}",
            genomic_prior.get_shape(),
            genomic_prior.get_rate(),
        );
        eprintln!(
            "Nongenomic Gamma prior estimated with shape {} and rate {}",
            non_genomic_prior.get_shape(),
            non_genomic_prior.get_rate(),
        );
        ParametricClusterModel::new(
            GammaMixture::new(
                genomic_prior,
                non_genomic_prior,
                counts_stats.weight / total_stats.weight,
            ),
            quality_func,
            self.threshold,
            alphas,
        )
    }

    pub fn estimate_prior(counts: &[usize]) -> GammaDistribution {
        let observations = counts.len() as f64;
        let mut sum = 0.0;
        let mut sum2 = 0.0;
        for &count in counts {
            sum += count as f64;
            sum2 += count as f64 * count as f64;
        }

        let mut prior = Self::moment_method_estimator(sum, sum2, observations);
        for _ in 0..10 {
            let mut digamma_sum = 0.0;
            let mut trigamma_sum = 0.0;
            for &count in counts {
                digamma_sum += digamma(count as f64 + prior.get_shape());
                trigamma_sum += trigamma(count as f64 + prior.get_shape());
            }

            let direction = Self::move_direction(
                prior.get_shape(),
                sum,
                observations,
                digamma_sum,
                trigamma_sum,
                1e-4,
            );
            if direction.direction.abs() < 1e-3 || direction.gradient_norm < 1e-4 {
                break;
            }
            prior = Self::update(prior, &direction, 1e-2);
        }
        prior
    }

    fn for_each_sufficient_stat(
        &self,
        stats: &mut [ClusterSufficientStat],
        visit: impl Fn(&mut ClusterSufficientStat) + Sync,
    ) {
        let chunk_size = stats.len().div_ceil(self.num_threads).max(1);
        thread::scope(|scope| {
            for chunk in stats.chunks_mut(chunk_size) {
                let visit = &visit;
                scope.spawn(move || {
                    for stat in chunk {
                        visit(stat);
                    }
                });
            }
        });
    }
}
