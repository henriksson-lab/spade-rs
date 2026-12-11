// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::thread;

use crate::common::adt::concurrent_dsu::ConcurrentDsu;
use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;

use super::hkmer::{HKmer, K};
use super::kmer_data::{KmerData, KmerStat};

pub struct OneErrorClustering<'a> {
    data: &'a KmerData,
    clusters: ConcurrentDsu,
}

impl<'a> OneErrorClustering<'a> {
    pub fn new(data: &'a KmerData, num_threads: usize) -> Self {
        let clustering = Self {
            data,
            clusters: ConcurrentDsu::new(data.size()),
        };
        let chunk_size = data.size().div_ceil(num_threads.max(1)).max(1);
        thread::scope(|scope| {
            let clustering = &clustering;
            for start in (0..data.size()).step_by(chunk_size) {
                scope.spawn(move || {
                    for index in start..(start + chunk_size).min(data.size()) {
                        let stat = &data[index];
                        if stat.count > 0 {
                            clustering.try_correction(stat, index);
                        }
                    }
                });
            }
        });
        clustering
    }

    fn try_merge_clusters(&self, source: HKmer, source_idx: usize, fixed: HKmer) -> bool {
        let fixed_idx = self.data.checking_seq_idx(&fixed);
        if fixed_idx == INVALID_IDX || self.data[fixed_idx].count <= 0 {
            return false;
        }

        self.clusters.unite(source_idx, fixed_idx);
        self.clusters
            .unite(self.data.seq_idx(&!source), self.data.seq_idx(&!fixed));
        true
    }

    fn try_correction(&self, source_stat: &KmerStat, source_idx: usize) {
        let source = source_stat.kmer;
        let mut fixed = source;
        for k in 0..K {
            let len = source[k].len();
            for corrected in len.saturating_sub(1).max(1)..=len + 1 {
                if corrected != len {
                    fixed[k].set_len(corrected);
                    self.try_merge_clusters(source, source_idx, fixed);
                }
            }
            fixed[k].set_len(len);
        }
    }

    pub fn fill_classes(&self, clusters: &mut Vec<Vec<usize>>) {
        self.clusters.get_sets(clusters);
    }
}
