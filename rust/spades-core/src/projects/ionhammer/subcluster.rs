// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{collections::BTreeSet, sync::OnceLock, thread};

use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;

use super::config_struct::{CenterType, HammerConfig};
use super::consensus::consensus;
use super::h_seq::HomopolymerRun;
use super::hkmer::{HKmer, K, hkmer_distance};
use super::kmer_data::{CountCmp, KmerData, KmerStat};
use super::math::gamma_q_inva;
use super::normal_quality_model::NormalClusterModel;

struct CenterUpdate {
    index: usize,
    posterior_quality: f64,
    dist_one_center: bool,
}

pub struct GenomicHKmersEstimator<'a> {
    cluster_model: &'a NormalClusterModel,
    config: &'a HammerConfig,
    consensus_type: CenterType,
    zero_count_threshold: OnceLock<f64>,
    good_kmers: usize,
    skip_kmers: usize,
    reassigned_by_consensus: usize,
}

impl<'a> GenomicHKmersEstimator<'a> {
    pub fn new(
        cluster_model: &'a NormalClusterModel,
        config: &'a HammerConfig,
        consensus_type: CenterType,
    ) -> Self {
        Self {
            cluster_model,
            config,
            consensus_type,
            zero_count_threshold: OnceLock::new(),
            good_kmers: 0,
            skip_kmers: 0,
            reassigned_by_consensus: 0,
        }
    }

    pub fn find_dist_one_full_dels(&self, data: &KmerData, stat: &KmerStat) -> Vec<usize> {
        let mut indices = Vec::new();
        let source = stat.kmer;
        for k in 1..K {
            let mut fixed = source;
            for j in k + 1..K {
                fixed[j] = fixed[j - 1];
            }

            let previous = source[k - 1];
            let next = source[k];
            for nuc in 0..4 {
                if nuc == previous.nucl() || nuc == next.nucl() {
                    continue;
                }

                fixed[k] = HomopolymerRun::new(nuc, 1);
                let idx = data.checking_seq_idx(&fixed);
                if idx != INVALID_IDX {
                    indices.push(idx);
                }
            }
        }
        indices
    }

    pub fn get_center_idx(data: &KmerData, cluster: &[usize]) -> usize {
        if cluster.len() == 1 {
            return cluster[0];
        }

        let center = Self::center(data, cluster);
        let mut index = data.checking_seq_idx(&center);
        if index == INVALID_IDX {
            index = cluster[0];
            let mut best_qual = data[index].qual;
            for &i in cluster {
                if data[i].qual < best_qual {
                    index = i;
                    best_qual = data[i].qual;
                }
            }
        }
        index
    }

    pub fn generate_likelihood(&self, from: &HKmer, to: &HKmer) -> f64 {
        from.iter()
            .zip(to.iter())
            .map(|(from, to)| {
                NormalClusterModel::error_log_likelihood(i32::from(from.len()), i32::from(to.len()))
            })
            .sum()
    }

    pub fn center(data: &KmerData, kmers: &[usize]) -> HKmer {
        let mut result = HKmer::default();
        for i in 0..K {
            let mut scores = [[0.0; 64]; 4];
            for &idx in kmers {
                let stat = &data[idx];
                let run = stat.kmer[i];
                scores[usize::from(run.nucl())][usize::from(run.len())] +=
                    f64::from(stat.count) * (1.0 - f64::from(stat.qual).exp());
            }
            result[i] = consensus(&scores).0;
        }
        result
    }

    pub fn by_posterior_qual_center(&self, data: &KmerData, kmers: &[usize]) -> HKmer {
        let mut result = HKmer::default();
        for i in 0..K {
            let mut scores = [[0.0; 64]; 4];
            for &idx in kmers {
                let stat = &data[idx];
                let run = stat.kmer[i];
                scores[usize::from(run.nucl())][usize::from(run.len())] +=
                    f64::from(stat.count) * self.cluster_model.genomic_log_likelihood(stat).exp();
            }
            result[i] = consensus(&scores).0;
        }
        result
    }

    fn cluster_updates(&self, data: &KmerData, cluster: &mut [usize]) -> Vec<CenterUpdate> {
        cluster.sort_unstable_by(|&lhs, &rhs| CountCmp::new(data).compare(lhs, rhs));
        let mut qualities = Vec::new();
        let mut candidates = Vec::new();
        for (i, &idx) in cluster.iter().enumerate() {
            let stat = &data[idx];
            if (stat.count as u32) < self.config.subcluster_min_count && i > 0 {
                break;
            }

            let quality = self.cluster_model.stat_transform(stat);
            let posterior = self.cluster_model.genomic_log_likelihood(stat);
            if posterior.is_finite() && (posterior > self.config.subcluster_threshold || i == 0) {
                candidates.push(idx);
                qualities.push(quality);
            }
        }

        let mut dist_one_best_qualities = qualities.clone();
        let mut count_thresholds = vec![0.0; qualities.len()];
        let mut kmer_error_rates = Vec::with_capacity(candidates.len());
        for (i, &index) in candidates.iter().enumerate() {
            let candidate = &data[index];
            kmer_error_rates.push(
                self.generate_likelihood(&candidate.kmer, &candidate.kmer)
                    .exp(),
            );
            for (j, &parent_index) in candidates[..i].iter().enumerate() {
                let parent = &data[parent_index];
                let dist = hkmer_distance(&parent.kmer, &candidate.kmer).levenshtein;
                if self.config.subcluster_filter_by_count_enabled {
                    let mult = self.config.subcluster_count_mult.powf(dist);
                    count_thresholds[i] += mult * f64::from(parent.count) / kmer_error_rates[j];
                }
                if dist <= 1.0 {
                    dist_one_best_qualities[i] = dist_one_best_qualities[i].min(qualities[j]);
                }
            }
            for parent_index in self.find_dist_one_full_dels(data, candidate) {
                let parent = &data[parent_index];
                dist_one_best_qualities[i] =
                    dist_one_best_qualities[i].min(self.cluster_model.stat_transform(parent));
                if self.config.subcluster_filter_by_count_enabled {
                    count_thresholds[i] += self.config.subcluster_count_mult
                        * f64::from(parent.count)
                        / 10.0
                        / self.generate_likelihood(&parent.kmer, &parent.kmer).exp();
                }
            }
        }

        let mut center_candidates = Vec::new();
        for (i, &index) in candidates.iter().enumerate() {
            let candidate = &data[index];
            if self.config.subcluster_filter_by_count_enabled {
                let count_threshold = count_thresholds[i];
                let upper_count_threshold = if count_threshold == 0.0 {
                    *self
                        .zero_count_threshold
                        .get_or_init(|| gamma_q_inva(1.0, 0.99) - 1.0)
                } else {
                    gamma_q_inva(count_threshold + 1.0, 0.99) - 1.0
                };
                if f64::from(candidate.count) <= upper_count_threshold {
                    continue;
                }
            }
            if i != 0
                && dist_one_best_qualities[i] * self.config.subcluster_qual_mult < qualities[i]
                && !self.cluster_model.is_high_quality(candidate)
            {
                continue;
            }

            center_candidates.push(index);
        }

        if center_candidates.is_empty() {
            return Vec::new();
        }

        if self.consensus_type != CenterType::CountArgmax {
            let k = center_candidates.len();
            let mut subclusters = vec![Vec::new(); k];
            for &kmer_idx in cluster.iter() {
                let kmer = &data[kmer_idx].kmer;
                let mut dist = f64::INFINITY;
                let mut cidx = k;
                let mut count = 0;
                for (j, &center_idx) in center_candidates.iter().enumerate() {
                    let center = &data[center_idx];
                    let center_dist = hkmer_distance(kmer, &center.kmer).levenshtein;
                    let center_count = center.count as usize;
                    if center_dist < dist || (center_dist == dist && count < center_count) {
                        cidx = j;
                        dist = center_dist;
                        count = center_count;
                    }
                }
                subclusters[cidx].push(kmer_idx);
            }

            let mut center_set = BTreeSet::new();
            for (i, subcluster) in subclusters.iter().enumerate() {
                let center = match self.consensus_type {
                    CenterType::ByPosteriorQuality => {
                        self.by_posterior_qual_center(data, subcluster)
                    }
                    CenterType::CountArgmax | CenterType::Consensus => {
                        Self::center(data, subcluster)
                    }
                };
                let idx = data.checking_seq_idx(&center);
                if (k == 1 && idx != INVALID_IDX) || idx == center_candidates[i] {
                    center_set.insert(idx);
                }
            }
            center_candidates = center_set.into_iter().collect();
        }

        center_candidates
            .iter()
            .map(|&index| {
                let candidate = &data[index];
                let dist_one_center = center_candidates.iter().any(|&neighbor| {
                    hkmer_distance(&candidate.kmer, &data[neighbor].kmer).hamming == 1.0
                });
                let quality = self.cluster_model.genomic_log_likelihood(candidate);
                CenterUpdate {
                    index,
                    posterior_quality: if quality.is_finite() {
                        quality.max(-1000.0)
                    } else {
                        -1000.0
                    },
                    dist_one_center,
                }
            })
            .collect()
    }

    fn apply_updates(&mut self, data: &mut KmerData, updates: Vec<CenterUpdate>) {
        for update in updates {
            let stat = &mut data[update.index];
            let was_good = stat.good(self.config);
            stat.posterior_genomic_ll = update
                .posterior_quality
                .max(f64::from(stat.posterior_genomic_ll))
                as f32;
            stat.dist_one_subcluster |= update.dist_one_center;
            if !was_good && stat.good(self.config) {
                self.good_kmers += 1;
            }
            if !was_good && stat.skip(self.config) {
                self.skip_kmers += 1;
            }
            if was_good {
                self.reassigned_by_consensus += 1;
            }
        }
    }

    pub fn proceed_cluster(&mut self, data: &mut KmerData, cluster: &mut [usize]) {
        let updates = self.cluster_updates(data, cluster);
        self.apply_updates(data, updates);
    }

    pub fn proceed_clusters(
        &mut self,
        data: &mut KmerData,
        clusters: &mut [Vec<usize>],
        num_threads: usize,
    ) {
        const BATCH_SIZE_PER_THREAD: usize = 512;
        let num_threads = num_threads.max(1);
        if num_threads == 1 {
            // Center selection depends only on the k-mer, quality and count.
            // Apply the results immediately in the same cluster order.
            for cluster in clusters {
                self.proceed_cluster(data, cluster);
            }
            return;
        }
        for batch in clusters.chunks_mut(num_threads * BATCH_SIZE_PER_THREAD) {
            let updates = thread::scope(|scope| {
                let estimator = &*self;
                let data = &*data;
                let chunk_size = batch.len().div_ceil(num_threads).max(1);
                let tasks: Vec<_> = batch
                    .chunks_mut(chunk_size)
                    .map(|chunk| {
                        scope.spawn(move || {
                            chunk
                                .iter_mut()
                                .flat_map(|cluster| estimator.cluster_updates(data, cluster))
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect();
                tasks
                    .into_iter()
                    .map(|task| {
                        task.join()
                            .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
                    })
                    .collect::<Vec<_>>()
            });
            for worker_updates in updates {
                self.apply_updates(data, worker_updates);
            }
        }
    }
}

impl Drop for GenomicHKmersEstimator<'_> {
    fn drop(&mut self) {
        eprintln!("Good kmers: {}", self.good_kmers);
        eprintln!("Perfect kmers: {}", self.skip_kmers);
        eprintln!("Reassigned by consensus: {}", self.reassigned_by_consensus);
    }
}
