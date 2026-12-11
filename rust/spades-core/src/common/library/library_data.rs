// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::path::PathBuf;

use serde::{Deserialize, Serialize};

use crate::common::io::serialize_yaml_float;

use super::library::LibraryMetadata;

#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct LibraryData {
    #[serde(rename = "unmerged read length")]
    pub unmerged_read_length: usize,
    #[serde(rename = "merged read length")]
    pub merged_read_length: usize,
    #[serde(rename = "insert size mean", serialize_with = "serialize_yaml_float")]
    pub mean_insert_size: f64,
    #[serde(
        rename = "insert size deviation",
        serialize_with = "serialize_yaml_float"
    )]
    pub insert_size_deviation: f64,
    #[serde(
        rename = "insert size left quantile",
        serialize_with = "serialize_yaml_float"
    )]
    pub insert_size_left_quantile: f64,
    #[serde(
        rename = "insert size right quantile",
        serialize_with = "serialize_yaml_float"
    )]
    pub insert_size_right_quantile: f64,
    #[serde(rename = "insert size median", serialize_with = "serialize_yaml_float")]
    pub median_insert_size: f64,
    #[serde(rename = "insert size mad", serialize_with = "serialize_yaml_float")]
    pub insert_size_mad: f64,
    #[serde(rename = "insert size distribution")]
    pub insert_size_distribution: BTreeMap<i32, usize>,
    #[serde(rename = "pi threshold", serialize_with = "serialize_yaml_float")]
    pub pi_threshold: f64,
    #[serde(rename = "binary reads info")]
    pub binary_reads_info: BinaryReadsInfo,
    #[serde(rename = "single reads mapped")]
    pub single_reads_mapped: bool,
    #[serde(rename = "library index")]
    pub lib_index: usize,
    #[serde(rename = "number of reads")]
    pub read_count: usize,
    #[serde(rename = "total nucleotides")]
    pub total_nucls: u64,
    #[serde(rename = "read cloud info")]
    pub read_cloud_info: ReadCloudInfo,
}

impl LibraryData {
    pub fn clear(&mut self) {
        *self = Self::default();
    }
}

impl LibraryMetadata for LibraryData {}

#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct BinaryReadsInfo {
    #[serde(rename = "binary converted")]
    pub binary_converted: bool,
    #[serde(rename = "bin reads info file")]
    pub bin_reads_info_file: PathBuf,
    #[serde(rename = "paired read prefix")]
    pub paired_read_prefix: String,
    #[serde(rename = "merged read prefix")]
    pub merged_read_prefix: String,
    #[serde(rename = "single read prefix")]
    pub single_read_prefix: String,
    #[serde(rename = "chunk num")]
    pub chunk_num: usize,
}

#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct ReadCloudInfo {
    #[serde(rename = "fragment length distribution")]
    pub fragment_length_distribution: BTreeMap<u64, usize>,
}
