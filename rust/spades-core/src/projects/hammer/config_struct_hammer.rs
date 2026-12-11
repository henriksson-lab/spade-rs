// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    io,
    path::{Path, PathBuf},
};

use crate::common::{configs::config_common::InfoTree, library::library::DataSet};

pub struct HammerConfig {
    pub dataset: DataSet,
    pub input_working_dir: PathBuf,
    pub input_trim_quality: i32,
    pub input_qvoffset_opt: Option<i32>,
    pub input_qvoffset: i32,
    pub output_dir: PathBuf,
    pub general_do_everything_after_first_iteration: bool,
    pub general_hard_memory_limit: i32,
    pub general_max_nthreads: u32,
    pub general_tau: i32,
    pub general_max_iterations: u32,
    pub general_debug: bool,
    pub count_do: bool,
    pub count_numfiles: u32,
    pub count_merge_nthreads: u32,
    pub count_split_buffer: usize,
    pub count_filter_singletons: bool,
    pub hamming_do: bool,
    pub hamming_blocksize_quadratic_threshold: u32,
    pub bayes_do: bool,
    pub bayes_nthreads: u32,
    pub bayes_singleton_threshold: f64,
    pub bayes_nonsingleton_threshold: f64,
    pub bayes_discard_only_singletons: bool,
    pub bayes_debug_output: u32,
    pub bayes_use_hamming_dist: bool,
    pub bayes_hammer_mode: bool,
    pub bayes_write_solid_kmers: bool,
    pub bayes_write_bad_kmers: bool,
    pub bayes_initial_refine: bool,
    pub expand_do: bool,
    pub expand_max_iterations: u32,
    pub expand_nthreads: u32,
    pub expand_write_each_iteration: bool,
    pub expand_write_kmers_result: bool,
    pub correct_do: bool,
    pub correct_discard_bad: bool,
    pub correct_use_threshold: bool,
    pub correct_threshold: f64,
    pub correct_readbuffer: u32,
    pub correct_nthreads: u32,
    pub correct_stats: bool,
}

impl HammerConfig {
    pub fn from_path(path: &Path) -> io::Result<Self> {
        Self::from_info(&InfoTree::from_path(path)?)
    }

    pub fn from_info(config: &InfoTree) -> io::Result<Self> {
        let threads: u32 = config.get("general_max_nthreads")?;
        let thread_limit = std::thread::available_parallelism().map_or(1, |threads| {
            u32::try_from(threads.get()).unwrap_or(u32::MAX)
        });
        Ok(Self {
            dataset: DataSet::from_path(config.get::<PathBuf>("dataset")?)?,
            input_working_dir: config.get("input_working_dir")?,
            input_trim_quality: config.get("input_trim_quality")?,
            input_qvoffset_opt: config
                .child("input_qvoffset")
                .and_then(|offset| offset.data().trim_ascii().parse().ok()),
            input_qvoffset: 0,
            output_dir: config.get("output_dir")?,
            general_do_everything_after_first_iteration: config
                .get("general_do_everything_after_first_iteration")?,
            general_hard_memory_limit: config.get("general_hard_memory_limit")?,
            general_max_nthreads: threads.min(thread_limit),
            general_tau: config.get("general_tau")?,
            general_max_iterations: config.get("general_max_iterations")?,
            general_debug: config.get("general_debug")?,
            count_do: config.get("count_do")?,
            count_numfiles: config.get("count_numfiles")?,
            count_merge_nthreads: config.get("count_merge_nthreads")?,
            count_split_buffer: config.get("count_split_buffer")?,
            count_filter_singletons: config.get("count_filter_singletons")?,
            hamming_do: config.get("hamming_do")?,
            hamming_blocksize_quadratic_threshold: config
                .get("hamming_blocksize_quadratic_threshold")?,
            bayes_do: config.get("bayes_do")?,
            bayes_nthreads: config.get("bayes_nthreads")?,
            bayes_singleton_threshold: config.get("bayes_singleton_threshold")?,
            bayes_nonsingleton_threshold: config.get("bayes_nonsingleton_threshold")?,
            bayes_discard_only_singletons: config.get("bayes_discard_only_singletons")?,
            bayes_debug_output: config.get("bayes_debug_output")?,
            bayes_use_hamming_dist: config.get("bayes_use_hamming_dist")?,
            bayes_hammer_mode: config.get("bayes_hammer_mode")?,
            bayes_write_solid_kmers: config.get("bayes_write_solid_kmers")?,
            bayes_write_bad_kmers: config.get("bayes_write_bad_kmers")?,
            bayes_initial_refine: config.get("bayes_initial_refine")?,
            expand_do: config.get("expand_do")?,
            expand_max_iterations: config.get("expand_max_iterations")?,
            expand_nthreads: config.get("expand_nthreads")?,
            expand_write_each_iteration: config.get("expand_write_each_iteration")?,
            expand_write_kmers_result: config.get("expand_write_kmers_result")?,
            correct_do: config.get("correct_do")?,
            correct_discard_bad: config.get("correct_discard_bad")?,
            correct_use_threshold: config.get("correct_use_threshold")?,
            correct_threshold: config.get("correct_threshold")?,
            correct_readbuffer: config.get("correct_readbuffer")?,
            correct_nthreads: config.get("correct_nthreads")?,
            correct_stats: config.get("correct_stats")?,
        })
    }
}
