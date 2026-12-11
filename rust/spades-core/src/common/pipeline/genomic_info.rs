// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use serde::{Deserialize, Serialize};

use crate::common::io::serialize_yaml_float;

fn zero_f64(value: &f64) -> bool {
    *value == 0.0
}
fn zero_usize(value: &usize) -> bool {
    *value == 0
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize)]
#[serde(default)]
pub struct GenomicInfo {
    #[serde(
        rename = "ec bound",
        skip_serializing_if = "zero_f64",
        serialize_with = "serialize_yaml_float"
    )]
    ec_bound: f64,
    #[serde(
        rename = "estimated mean",
        skip_serializing_if = "zero_f64",
        serialize_with = "serialize_yaml_float"
    )]
    estimated_mean: f64,
    #[serde(
        rename = "trusted bound",
        skip_serializing_if = "zero_f64",
        serialize_with = "serialize_yaml_float"
    )]
    trusted_bound: f64,
    #[serde(rename = "genome size", skip_serializing_if = "zero_usize")]
    genome_size: usize,
    #[serde(rename = "coverage histogram", skip_serializing_if = "Vec::is_empty")]
    cov_histogram: Vec<usize>,
}

impl GenomicInfo {
    pub fn cov_histogram(&self) -> &[usize] {
        &self.cov_histogram
    }
    pub fn set_cov_histogram(&mut self, histogram: Vec<usize>) {
        self.cov_histogram = histogram;
    }
    pub fn genome_size(&self) -> usize {
        self.genome_size
    }
    pub fn set_genome_size(&mut self, size: usize) {
        self.genome_size = size;
    }
    pub fn estimated_mean(&self) -> f64 {
        self.estimated_mean
    }
    pub fn set_estimated_mean(&mut self, mean: f64) {
        self.estimated_mean = mean;
    }
    pub fn ec_bound(&self) -> f64 {
        self.ec_bound
    }
    pub fn set_ec_bound(&mut self, bound: f64) {
        self.ec_bound = bound;
    }
    pub fn trusted_bound(&self) -> f64 {
        self.trusted_bound
    }
    pub fn set_trusted_bound(&mut self, bound: f64) {
        self.trusted_bound = bound;
    }
}
