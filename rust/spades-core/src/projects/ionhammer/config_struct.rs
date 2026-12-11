// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};

use serde::{Deserialize, de::DeserializeOwned};
use serde_yaml::Mapping;

use crate::common::library::library::DataSet;

#[derive(Clone, Copy, Debug, Default, Deserialize, Eq, PartialEq)]
pub enum HammerStage {
    #[default]
    #[serde(rename = "count")]
    KmerCounting = 1,
    #[serde(rename = "hamcluster")]
    HammingClustering,
    #[serde(rename = "subcluster")]
    SubClustering,
    #[serde(rename = "correct")]
    ReadCorrection,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, Eq, PartialEq)]
pub enum CenterType {
    #[default]
    #[serde(rename = "count_max")]
    CountArgmax,
    #[serde(rename = "consensus")]
    Consensus,
    #[serde(rename = "posterior_consensus")]
    ByPosteriorQuality,
}

pub struct HammerConfig {
    pub dataset: DataSet,
    pub working_dir: PathBuf,
    pub output_dir: PathBuf,
    pub max_nthreads: u32,
    pub tau: u32,
    pub hard_memory_limit: u32,
    pub count_split_buffer: usize,
    pub kmer_qual_threshold: f64,
    pub center_qual_threshold: f64,
    pub delta_score_threshold: f64,
    pub keep_uncorrected_ends: bool,
    pub debug_mode: bool,
    pub start_stage: HammerStage,
    pub sample_rate: f64,
    pub max_full_del: u32,
    pub max_indel: u32,
    pub max_second_indel: u32,
    pub max_from_zero_insertion: u32,
    pub oracle_path: String,
    pub subcluster_min_count: u32,
    pub good_threshold: f64,
    pub skip_threshold: f64,
    pub subcluster_threshold: f64,
    pub subcluster_filter_by_count_enabled: bool,
    pub queue_limit_multiplier: i32,
    pub dist_one_subcluster_alpha: f64,
    pub subcluster_qual_mult: f64,
    pub subcluster_count_mult: f64,
    pub correction_penalty: f64,
    pub bad_kmer_penalty: f64,
    pub count_dist_eps: f64,
    pub count_dist_skip_quantile: f64,
    pub noise_filter_count_threshold: u32,
    pub center_type: CenterType,
}

impl HammerConfig {
    pub fn from_path(filename: &Path) -> io::Result<Self> {
        let source = BufReader::new(File::open(filename)?);
        let mapping = serde_yaml::from_reader(source)
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        Self::from_yaml(mapping).map_err(|error| {
            io::Error::new(error.kind(), format!("{}: {error}", filename.display()))
        })
    }

    fn from_yaml(mapping: Mapping) -> io::Result<Self> {
        let mut fields = ConfigFields(mapping);
        let dataset_path = fields.required::<PathBuf>("dataset")?;
        let threads = fields.optional("max_nthreads", 1_u32)?;
        let num_cpus = std::thread::available_parallelism()
            .map_or(1, |count| u32::try_from(count.get()).unwrap_or(u32::MAX));
        let thread_limit = std::env::var("OMP_NUM_THREADS")
            .ok()
            .and_then(|value| value.split(',').next()?.trim().parse::<u32>().ok())
            .filter(|&count| count > 0)
            .unwrap_or(num_cpus);
        let config = Self {
            dataset: DataSet::from_path(dataset_path)?,
            working_dir: fields.optional("working_dir", ".".into())?,
            output_dir: fields.optional("output_dir", ".".into())?,
            max_nthreads: threads.min(thread_limit),
            tau: fields.required("tau")?,
            hard_memory_limit: fields.required("hard_memory_limit")?,
            count_split_buffer: fields.optional("count_split_buffer", 0)?,
            kmer_qual_threshold: fields.required("kmer_qual_threshold")?,
            center_qual_threshold: fields.required("center_qual_threshold")?,
            delta_score_threshold: fields.required("delta_score_threshold")?,
            keep_uncorrected_ends: fields.required("keep_uncorrected_ends")?,
            debug_mode: fields.optional("debug_mode", false)?,
            start_stage: fields.optional("start_stage", HammerStage::default())?,
            sample_rate: fields.optional("sample_rate", 1.0)?,
            max_full_del: fields.optional("max_full_del", 1)?,
            max_indel: fields.optional("max_indel", 3)?,
            max_second_indel: fields.optional("max_second_indel", 1)?,
            max_from_zero_insertion: fields.optional("max_from_zero_insertion", 1)?,
            oracle_path: fields.optional("oracle_path", String::new())?,
            subcluster_min_count: fields.optional("subcluster_min_count", 15)?,
            good_threshold: fields.optional("good_threshold", -0.69)?,
            skip_threshold: fields.optional("skip_threshold", -0.01)?,
            subcluster_threshold: fields.optional("subcluster_threshold", -0.001)?,
            subcluster_filter_by_count_enabled: fields
                .optional("subcluster_filter_by_count", true)?,
            queue_limit_multiplier: fields.optional("queue_limit_multiplier", 500)?,
            dist_one_subcluster_alpha: fields.optional("dist_one_subcluster_alpha", 0.51)?,
            subcluster_qual_mult: fields.optional("subcluster_qual_mult", 1.0)?,
            subcluster_count_mult: fields.optional("subcluster_count_mult", 0.3)?,
            correction_penalty: fields.optional("correction_penalty", -7.0)?,
            bad_kmer_penalty: fields.optional("bad_kmer_penalty", -20.0)?,
            count_dist_eps: fields.optional("count_dist_eps", 1e-3)?,
            count_dist_skip_quantile: fields.optional("count_dist_skip_quantile", 0.05)?,
            noise_filter_count_threshold: fields.optional("noise_filter_count_threshold", 3)?,
            center_type: fields.optional("center_type", CenterType::default())?,
        };
        if let Some(key) = fields.0.keys().next() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unknown IonHammer config key {key:?}"),
            ));
        }
        Ok(config)
    }
}

struct ConfigFields(Mapping);

impl ConfigFields {
    fn required<T: DeserializeOwned>(&mut self, key: &str) -> io::Result<T> {
        self.get(key)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("missing IonHammer config key {key}"),
            )
        })
    }

    fn optional<T: DeserializeOwned>(&mut self, key: &str, default: T) -> io::Result<T> {
        Ok(self.get(key)?.unwrap_or(default))
    }

    fn get<T: DeserializeOwned>(&mut self, key: &str) -> io::Result<Option<T>> {
        self.0
            .remove(key)
            .map(|value| {
                serde_yaml::from_value(value).map_err(|error| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("{key}: {error}"))
                })
            })
            .transpose()
    }
}
