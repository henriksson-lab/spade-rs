// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

use super::config_struct::HammerConfig;
use super::hkmer::HKmer;
use super::kmer_data::KmerData;
use super::kmer_helpers::HKmerSet;
use super::reference::GenomReferenceOracle;
use super::subcluster::GenomicHKmersEstimator;

#[derive(Clone, Copy, Debug, Default)]
pub struct KmerQualitySample {
    pub quality: f64,
    pub posterior: f64,
    pub count: usize,
    pub idx: usize,
}

impl KmerQualitySample {
    pub fn new(quality: f64, posterior: f64, count: usize, idx: usize) -> Self {
        Self {
            quality,
            posterior,
            count,
            idx,
        }
    }
}

#[derive(Default)]
pub struct KmerQualitySamples {
    samples: Vec<KmerQualitySample>,
}

impl KmerQualitySamples {
    pub fn add(&mut self, sample: KmerQualitySample) {
        self.samples.push(sample);
    }

    pub fn print_info(&self, message: &str) {
        if self.samples.is_empty() {
            return;
        }

        let mut quality: Vec<_> = self.samples.iter().map(|sample| sample.quality).collect();
        let mut sum = 0.0;
        let mut sum2 = 0.0;
        for &q in &quality {
            sum += q;
            sum2 += q * q;
        }
        let mean = sum / quality.len() as f64;
        let sd = sum2 / quality.len() as f64 - mean * mean;
        quality.sort_unstable_by(f64::total_cmp);

        let quantile = |fraction| quality[(quality.len() as f64 * fraction) as usize];
        eprintln!(
            "{message}\nmean\tmedian\tsd\t0.01\t0.99\t0.001\t0.999\n{mean}\t{}\t{sd}\t{}\t{}\t{}\t{}",
            quality[quality.len() / 2],
            quantile(0.01),
            quantile(0.99),
            quantile(0.001),
            quantile(0.999),
        );
    }

    pub fn iter(&self) -> impl Iterator<Item = &KmerQualitySample> {
        self.samples.iter()
    }
}

pub struct ClusteringQuality<'a> {
    oracle: &'a GenomReferenceOracle,
    config: &'a HammerConfig,
    singleton_kmers: HKmerSet,
    non_singleton_kmers: HKmerSet,
    center_cluster_kmers: HKmerSet,
    good_kmers: HKmerSet,
    bad_kmers: HKmerSet,
    genomic_centers: KmerQualitySamples,
    non_genomic_centers: KmerQualitySamples,
}

impl<'a> ClusteringQuality<'a> {
    pub fn new(oracle: &'a GenomReferenceOracle, config: &'a HammerConfig) -> Self {
        Self {
            oracle,
            config,
            singleton_kmers: HKmerSet::default(),
            non_singleton_kmers: HKmerSet::default(),
            center_cluster_kmers: HKmerSet::default(),
            good_kmers: HKmerSet::default(),
            bad_kmers: HKmerSet::default(),
            genomic_centers: KmerQualitySamples::default(),
            non_genomic_centers: KmerQualitySamples::default(),
        }
    }

    fn add_singleton(&mut self, data: &KmerData, indices: &[usize]) {
        debug_assert_eq!(indices.len(), 1);
        self.singleton_kmers.insert(data[indices[0]].kmer);
    }

    fn add_non_singleton(&mut self, data: &KmerData, indices: &[usize]) {
        self.non_singleton_kmers
            .extend(indices.iter().map(|&idx| data[idx].kmer));
    }

    pub fn add_cluster(&mut self, data: &KmerData, indices: &[usize]) {
        let center = if indices.len() == 1 {
            self.add_singleton(data, indices);
            data[indices[0]].kmer
        } else {
            self.add_non_singleton(data, indices);
            GenomicHKmersEstimator::center(data, indices)
        };
        self.center_cluster_kmers.insert(center);
    }

    pub fn add_kmer(&mut self, data: &KmerData, idx: usize) {
        let stat = &data[idx];
        let kmer = stat.kmer;
        if stat.good(self.config) {
            self.good_kmers.insert(kmer);
        } else {
            self.bad_kmers.insert(kmer);
        }
        let quality_sample = KmerQualitySample::new(
            f64::from(stat.qual),
            f64::from(stat.posterior_genomic_ll).exp(),
            stat.count as usize,
            idx,
        );
        if self.oracle.is_genomic(&kmer) {
            self.genomic_centers.add(quality_sample);
        } else {
            self.non_genomic_centers.add(quality_sample);
        }
    }

    pub fn info(&self, data: &KmerData) -> io::Result<()> {
        self.oracle
            .kmer_set_stats(&self.singleton_kmers, "Singletons");
        self.oracle
            .kmer_set_stats(&self.non_singleton_kmers, "NonSingletons");
        self.oracle
            .kmer_set_stats(&self.center_cluster_kmers, "Center cluster kmers");
        self.oracle.kmer_set_stats(&self.good_kmers, "Good kmers");
        self.oracle
            .kmer_set_stats(&self.bad_kmers, "Bad not-filtered by clustering kmers");

        let mut output = BufWriter::new(File::create("quality_samples.tsv")?);
        writeln!(
            output,
            "is_genomic\tlength\tmax_run_length\tquality\tposterior\tcount"
        )?;
        for (is_genomic, centers) in [(1, &self.genomic_centers), (0, &self.non_genomic_centers)] {
            for entry in centers.iter() {
                let kmer = &data[entry.idx].kmer;
                writeln!(
                    output,
                    "{is_genomic}\t{}\t{}\t{}\t{}\t{}",
                    kmer.size(),
                    self.max_run_length(kmer),
                    entry.quality,
                    entry.posterior,
                    entry.count,
                )?;
            }
        }
        output.flush()
    }

    pub fn max_run_length(&self, kmer: &HKmer) -> usize {
        kmer.max_run_length()
    }
}
