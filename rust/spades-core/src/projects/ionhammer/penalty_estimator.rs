// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::io::reads::single_read::SingleRead;
use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;
use crate::common::sequence::sequence_tools::reverse_complement;

use super::config_struct::HammerConfig;
use super::gamma_poisson_model::{
    ClusterModelEstimator, GammaDistribution, PoissonGammaDistribution,
};
use super::hkmer::{HKmer, K};
use super::kmer_data::{KmerData, KmerStat};
use super::read_corrector_new::{ReadCorrectionPenalty, ReadCorrectionPenaltyFactory};
use super::read_corrector_structs_new::{CorrectionPenaltyState, IonEvent, PenaltyCalcer};
use super::valid_hkmer_generator::ValidHKmerGenerator;

type KmerGenerator<'a> = ValidHKmerGenerator<'a, K>;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Interval {
    pub left: usize,
    pub right: usize,
}

#[derive(Clone, Debug, Default)]
pub struct PenaltyState {
    likelihood: f64,
    last_correction_distances: u64,
    hkmer_distance_to_read: usize,
    read_kmer: HKmer,
}

impl CorrectionPenaltyState for PenaltyState {
    fn penalty(&self) -> f64 {
        self.likelihood
    }
}

pub struct Factory<'a> {
    data: &'a KmerData,
    config: &'a HammerConfig,
}

impl<'a> Factory<'a> {
    pub fn new(data: &'a KmerData, config: &'a HammerConfig) -> Self {
        Self { data, config }
    }
}

impl<'a> ReadCorrectionPenaltyFactory for Factory<'a> {
    type Calcer = GammaPoissonLikelihoodCalcer<'a>;

    fn create(&self, read: &[u8]) -> Self::Calcer {
        let mut generator =
            KmerGenerator::new(read, None, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        let mut counts = Vec::new();
        let mut sum_count = 0.0;
        let mut sum_weight = 0.0;

        while generator.has_more() {
            let idx = self.data.checking_seq_idx(generator.kmer());
            if idx != INVALID_IDX {
                let stat = &self.data[idx];
                if stat.skip(self.config) {
                    counts.push(stat.count as usize);
                }
                // The native float overload rounds the exponential before widening.
                let p = f64::from(stat.posterior_genomic_ll.exp());
                sum_count += p * f64::from(stat.count);
                sum_weight += p;
            }
            generator.next();
        }

        let read_prior = if counts.len() < 10 {
            GammaDistribution::new(sum_count + 0.1, sum_weight + 0.1)
        } else {
            ClusterModelEstimator::estimate_prior(&counts)
        };
        GammaPoissonLikelihoodCalcer::new(read_prior, self.data, self.config)
    }
}

pub struct GammaPoissonLikelihoodCalcer<'a> {
    count_distribution: PoissonGammaDistribution,
    upper_quantile: f64,
    lower_quantile: f64,
    noise_quantile_lower: usize,
    noise_quantile_upper: usize,
    data: &'a KmerData,
    config: &'a HammerConfig,
}

impl<'a> GammaPoissonLikelihoodCalcer<'a> {
    pub fn new(prior: GammaDistribution, data: &'a KmerData, config: &'a HammerConfig) -> Self {
        let count_distribution = PoissonGammaDistribution::new(prior);
        let upper_quantile = count_distribution.quantile(1.0 - config.count_dist_skip_quantile);
        let lower_quantile = count_distribution.quantile(config.count_dist_skip_quantile);
        let eps = config.count_dist_eps;
        let noise_quantile_lower = count_distribution.quantile(eps).max(1.0) as usize;
        let noise_quantile_upper = count_distribution.quantile(1.0 - eps) as usize;
        debug_assert!(lower_quantile < upper_quantile);

        Self {
            count_distribution,
            upper_quantile,
            lower_quantile,
            noise_quantile_lower,
            noise_quantile_upper,
            data,
            config,
        }
    }

    pub fn good(&self) -> impl Fn(&HKmer) -> bool + '_ {
        |kmer| self.is_good(kmer)
    }

    pub fn trim_left<'b>(&self, read: &'b [u8]) -> &'b [u8] {
        let mut generator =
            KmerGenerator::new(read, None, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        let mut offset = 0;
        while generator.has_more() {
            let hkmer = generator.kmer();
            if self.is_good(hkmer) {
                break;
            }
            offset += usize::from(hkmer[0].len());
            generator.next();
        }
        debug_assert!(offset == 0 || read.get(offset - 1) != read.get(offset));
        &read[offset..]
    }

    pub fn find_solid_island(
        &self,
        generator: &mut KmerGenerator<'_>,
        is_good_predicate: impl Fn(&HKmer) -> bool,
    ) -> Interval {
        let mut best = Interval {
            left: usize::MAX,
            right: usize::MAX,
        };
        let mut solid_length = 0;
        let mut left_pos = 0;
        let mut right_pos = 0;
        while generator.has_more() {
            let hkmer = generator.kmer();
            if is_good_predicate(hkmer) {
                let hkmer_start_position = generator.pos() - hkmer.size();
                let previous_end_position = generator.pos() - usize::from(hkmer[K - 1].len());
                if previous_end_position != right_pos {
                    left_pos = hkmer_start_position;
                }
                right_pos = generator.pos();
                if right_pos - left_pos > solid_length {
                    best = Interval {
                        left: left_pos,
                        right: right_pos,
                    };
                    solid_length = right_pos - left_pos;
                }
            }
            generator.next();
        }
        best
    }

    pub fn solid_island_good(&self, generator: &mut KmerGenerator<'_>) -> Interval {
        self.find_solid_island(generator, self.good())
    }

    pub fn solid_island_conservative(&self, generator: &mut KmerGenerator<'_>) -> Interval {
        self.find_solid_island(generator, |kmer| self.skip(kmer))
    }

    pub fn solid_island_sequence(&self, read: &[u8]) -> Interval {
        let mut generator =
            KmerGenerator::new(read, None, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        let conservative = self.solid_island_conservative(&mut generator);
        if conservative.left != conservative.right {
            return conservative;
        }
        generator.reset(read, None, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        self.solid_island_good(&mut generator)
    }

    pub fn solid_island_read(&self, read: &SingleRead) -> Interval {
        let mut generator =
            KmerGenerator::from_read(read, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        let conservative = self.solid_island_conservative(&mut generator);
        if conservative.left != conservative.right {
            return conservative;
        }
        let mut generator =
            KmerGenerator::from_read(read, KmerGenerator::DEFAULT_BAD_QUALITY_THRESHOLD);
        self.solid_island_good(&mut generator)
    }
}

impl PenaltyCalcer for GammaPoissonLikelihoodCalcer<'_> {
    type State = PenaltyState;

    fn create_state(&self, _: bool, _: usize) -> Self::State {
        PenaltyState::default()
    }

    fn update_initial(&self, state: &mut PenaltyState, event: IonEvent, _: Option<&KmerStat>) {
        state.read_kmer <<= event.fixed_hrun();
    }

    fn update(&self, state: &mut PenaltyState, event: IonEvent, stat: Option<&KmerStat>) {
        debug_assert!(event.fixed_size >= 0);
        if state.likelihood.is_infinite() {
            return;
        }
        let last_kmer_count = stat.map_or(0, |stat| stat.count as usize);

        let bits = 4;
        let mask = (1_u64 << bits) - 1;
        let dist = u64::from(event.fixed_size.abs_diff(event.observed_size)).min(mask);
        state.hkmer_distance_to_read += dist as usize;
        state.hkmer_distance_to_read -=
            ((state.last_correction_distances >> (bits * (K - 1))) & mask) as usize;
        state.last_correction_distances = (state.last_correction_distances << bits) | dist;
        state.read_kmer <<= event.observed_hrun();

        if state.hkmer_distance_to_read > K / 2 {
            state.likelihood = f64::NEG_INFINITY;
            return;
        }

        let good_stat = stat.filter(|stat| stat.good(self.config));
        if good_stat.is_none() || dist != 0 {
            let count = last_kmer_count
                .max(self.noise_quantile_lower)
                .min(self.noise_quantile_upper);
            state.likelihood +=
                state.hkmer_distance_to_read as f64 * self.config.correction_penalty;
            state.likelihood += self.count_distribution.log_likelihood(count);
        }
        state.likelihood += good_stat.map_or(self.config.bad_kmer_penalty, |stat| {
            f64::from(stat.posterior_genomic_ll).max(self.config.bad_kmer_penalty)
        });
    }

    fn skip(&self, kmer: &HKmer) -> bool {
        let idx = self.data.checking_seq_idx(kmer);
        if idx == INVALID_IDX {
            return false;
        }
        let stat = &self.data[idx];
        stat.good(self.config)
            && f64::from(stat.count) <= self.upper_quantile
            && f64::from(stat.count) >= self.lower_quantile
            && !stat.dist_one_subcluster
    }

    fn is_good(&self, kmer: &HKmer) -> bool {
        let idx = self.data.checking_seq_idx(kmer);
        idx != INVALID_IDX && self.data[idx].good(self.config)
    }
}

impl ReadCorrectionPenalty for GammaPoissonLikelihoodCalcer<'_> {
    fn solid_island(&self, read: &[u8]) -> (usize, usize) {
        let interval = self.solid_island_sequence(read);
        (interval.left, interval.right)
    }

    fn trim_bad_quality(&self, read: &[u8]) -> Vec<u8> {
        let reversed = reverse_complement(read);
        let trimmed = reverse_complement(self.trim_left(&reversed));
        self.trim_left(&trimmed).to_vec()
    }
}
