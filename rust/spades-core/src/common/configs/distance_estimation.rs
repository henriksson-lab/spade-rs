// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use super::config_common::{InfoTree, load};

#[derive(Clone, Copy, Debug)]
pub struct DistanceEstimatorConfig {
    pub linkage_distance_coeff: f64,
    pub max_distance_coeff: f64,
    pub max_distance_coeff_scaff: f64,
    pub clustered_filter_threshold: f64,
    pub raw_filter_threshold: u32,
    pub rounding_thr: f64,
    pub rounding_coeff: f64,
}

impl Default for DistanceEstimatorConfig {
    fn default() -> Self {
        Self {
            linkage_distance_coeff: 0.0,
            max_distance_coeff: 2.0,
            max_distance_coeff_scaff: 2000.0,
            clustered_filter_threshold: 2.0,
            raw_filter_threshold: 2,
            rounding_thr: 0.5,
            rounding_coeff: 0.0,
        }
    }
}

impl DistanceEstimatorConfig {
    pub fn load(&mut self, tree: &InfoTree, complete: bool) -> io::Result<()> {
        load(
            &mut self.linkage_distance_coeff,
            tree,
            "linkage_distance_coeff",
            complete,
        )?;
        load(
            &mut self.max_distance_coeff,
            tree,
            "max_distance_coeff",
            complete,
        )?;
        load(
            &mut self.max_distance_coeff_scaff,
            tree,
            "max_distance_coeff_scaff",
            complete,
        )?;
        load(
            &mut self.clustered_filter_threshold,
            tree,
            "clustered_filter_threshold",
            complete,
        )?;
        load(
            &mut self.raw_filter_threshold,
            tree,
            "raw_filter_threshold",
            complete,
        )?;
        load(&mut self.rounding_coeff, tree, "rounding_coeff", complete)?;
        load(&mut self.rounding_thr, tree, "rounding_threshold", complete)?;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SmoothingDistanceEstimatorConfig {
    pub threshold: usize,
    pub range_coeff: f64,
    pub delta_coeff: f64,
    pub percentage: f64,
    pub cutoff: usize,
    pub min_peak_points: usize,
    pub inv_density: f64,
    pub derivative_threshold: f64,
}

impl SmoothingDistanceEstimatorConfig {
    pub fn from_info(tree: &InfoTree) -> io::Result<Self> {
        Ok(Self {
            threshold: tree.get("threshold")?,
            range_coeff: tree.get("range_coeff")?,
            delta_coeff: tree.get("delta_coeff")?,
            percentage: tree.get("percentage")?,
            cutoff: tree.get("cutoff")?,
            min_peak_points: tree.get("min_peak_points")?,
            inv_density: tree.get("inv_density")?,
            derivative_threshold: tree.get("derivative_threshold")?,
        })
    }
}
