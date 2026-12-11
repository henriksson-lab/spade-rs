// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::{
    configs::config_common::InfoTree,
    math::xmath,
    modules::{
        coverage_model::kmer_coverage_model::KmerCoverageModel,
        simplification::ec_threshold_finder::{ErroneousConnectionThresholdFinder, Histogram},
    },
    pipeline::stage::{AssemblyStage, SavesPolicy},
};

use super::construction::ConstructionContext;

pub struct GenomicInfoFiller {
    probability_threshold: f64,
    strong_probability_threshold: f64,
    use_coverage_threshold: bool,
    coverage_threshold: f64,
}

impl GenomicInfoFiller {
    pub fn load(base: &InfoTree) -> io::Result<Self> {
        Ok(Self {
            probability_threshold: base.get("kmer_coverage_model.probability_threshold")?,
            strong_probability_threshold: base
                .get("kmer_coverage_model.strong_probability_threshold")?,
            use_coverage_threshold: base.get("kmer_coverage_model.use_coverage_threshold")?,
            coverage_threshold: base.get("kmer_coverage_model.coverage_threshold")?,
        })
    }

    pub fn apply_overlay(&mut self, overlay: &InfoTree) -> io::Result<()> {
        if let Some(value) = overlay.get_optional("kmer_coverage_model.probability_threshold")? {
            self.probability_threshold = value;
        }
        if let Some(value) =
            overlay.get_optional("kmer_coverage_model.strong_probability_threshold")?
        {
            self.strong_probability_threshold = value;
        }
        if let Some(value) = overlay.get_optional("kmer_coverage_model.use_coverage_threshold")? {
            self.use_coverage_threshold = value;
        }
        if let Some(value) = overlay.get_optional("kmer_coverage_model.coverage_threshold")? {
            self.coverage_threshold = value;
        }
        Ok(())
    }
}

fn extract(histogram: &Histogram) -> Vec<usize> {
    let last = histogram
        .last_key_value()
        .map_or(0, |(&coverage, _)| coverage);
    let mut result = vec![0; last];
    for (&coverage, &count) in histogram.range(1..) {
        result[coverage - 1] = count;
    }
    result
}

impl<C: ConstructionContext> AssemblyStage<C> for GenomicInfoFiller {
    fn name(&self) -> &str {
        "EC Threshold Finding"
    }

    fn id(&self) -> &str {
        "ec_threshold_finder"
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        let launch = context.launch_info();
        let uneven_depth = launch.mode.uneven_depth();
        let average_read_length = launch.dataset.average_read_length;
        let unmerged_read_length = launch.dataset.unmerged_read_length;
        let pack = context.graph_pack_mut();
        let k = f64::from(pack.k());
        let info = &mut pack.genomic_info;

        if uneven_depth {
            let finder = ErroneousConnectionThresholdFinder::new(&pack.graph, 0);
            let histogram = finder.construct_histogram();
            let average = finder.avg_coverage();
            let threshold = finder.find_threshold_from_histogram(&histogram);
            info.set_cov_histogram(extract(&histogram));
            info.set_ec_bound(if threshold < average {
                threshold
            } else {
                average
            });
            return Ok(());
        }

        let (genome_size, threshold, mean, low_threshold, converged) = {
            let mut model = KmerCoverageModel::new(
                info.cov_histogram(),
                self.probability_threshold,
                self.strong_probability_threshold,
            );
            model.fit()?;
            (
                model.get_genome_size(),
                model.get_error_threshold() as f64,
                model.get_mean_coverage(),
                model.get_low_threshold() as f64,
                model.converged(),
            )
        };

        info.set_genome_size(genome_size);
        info.set_ec_bound(threshold);
        if converged {
            info.set_estimated_mean(mean);
        }
        if self.use_coverage_threshold {
            if !xmath::gr(average_read_length, 0.0) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "expected a positive average read length",
                ));
            }
            let length = if xmath::gr(average_read_length, k) {
                average_read_length
            } else {
                unmerged_read_length as f64
            };
            let bound = if converged && self.coverage_threshold == 0.0 {
                low_threshold
            } else {
                self.coverage_threshold * ((length - k) / length)
            };
            info.set_trusted_bound(bound);
        }
        Ok(())
    }
}
