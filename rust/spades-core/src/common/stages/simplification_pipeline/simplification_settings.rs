// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::{
    assembly_graph::graph_support::parallel_processing::ParallelChunks,
    configs::launch_info::PipelineType, math::xmath,
};

pub struct LengthThresholdFinder;

impl LengthThresholdFinder {
    pub fn max_tip_length(read_length: usize, k: usize, coefficient: f64) -> usize {
        let length = xmath::round(k.min(read_length / 2) as f64 * coefficient) as usize;
        length.max(read_length)
    }

    pub fn max_bulge_length(k: usize, coefficient: f64, additive_coefficient: usize) -> usize {
        let length = xmath::round(k as f64 * coefficient) as usize;
        length.max(k.wrapping_add(additive_coefficient))
    }

    pub fn max_erroneous_connection_length(k: usize, parameter: usize) -> usize {
        k.wrapping_add(parameter)
    }

    pub fn max_tip_originated_ec_length(read_length: usize, k: usize, coefficient: f64) -> usize {
        Self::max_tip_length(read_length, k, coefficient)
            .wrapping_mul(2)
            .wrapping_sub(1)
    }
}

#[derive(Clone, Copy)]
pub struct SimplifInfoContainer {
    read_length: Option<usize>,
    detected_mean_coverage: Option<f64>,
    detected_coverage_bound: Option<f64>,
    main_iteration: bool,
    chunks: Option<ParallelChunks>,
    mode: PipelineType,
}

impl SimplifInfoContainer {
    pub fn new(mode: PipelineType) -> Self {
        Self {
            read_length: None,
            detected_mean_coverage: None,
            detected_coverage_bound: None,
            main_iteration: false,
            chunks: None,
            mode,
        }
    }

    pub fn read_length(&self) -> usize {
        self.read_length.expect("simplification read length")
    }

    pub fn detected_mean_coverage(&self) -> f64 {
        let mean = self
            .detected_mean_coverage
            .expect("simplification mean coverage");
        assert!(xmath::ge(mean, 0.0));
        mean
    }

    pub fn detected_coverage_bound(&self) -> f64 {
        let bound = self
            .detected_coverage_bound
            .expect("simplification coverage bound");
        assert!(xmath::ge(bound, 0.0));
        bound
    }

    pub fn main_iteration(&self) -> bool {
        self.main_iteration
    }

    pub fn chunk_cnt(&self) -> usize {
        self.parallel_chunks().count()
    }

    pub fn parallel_chunks(&self) -> ParallelChunks {
        self.chunks.expect("simplification chunk count")
    }

    pub fn mode(&self) -> PipelineType {
        self.mode
    }

    pub fn set_read_length(&mut self, read_length: usize) -> &mut Self {
        self.read_length = Some(read_length);
        self
    }

    pub fn set_detected_coverage_bound(&mut self, detected_coverage_bound: f64) -> &mut Self {
        self.detected_coverage_bound = Some(detected_coverage_bound);
        self
    }

    pub fn set_detected_mean_coverage(&mut self, detected_mean_coverage: f64) -> &mut Self {
        self.detected_mean_coverage = Some(detected_mean_coverage);
        self
    }

    pub fn set_main_iteration(&mut self, main_iteration: bool) -> &mut Self {
        self.main_iteration = main_iteration;
        self
    }

    pub fn set_chunk_cnt(&mut self, chunk_cnt: usize) -> &mut Self {
        self.set_parallel_chunks(chunk_cnt.into())
    }

    pub fn set_parallel_chunks(&mut self, chunks: ParallelChunks) -> &mut Self {
        self.chunks = Some(chunks);
        self
    }
}

impl Default for SimplifInfoContainer {
    fn default() -> Self {
        Self::new(PipelineType::default())
    }
}
