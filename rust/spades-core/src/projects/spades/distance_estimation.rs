// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::configs::config_common::InfoTree;
use crate::common::configs::distance_estimation::{
    DistanceEstimatorConfig, SmoothingDistanceEstimatorConfig,
};
use crate::common::configs::launch_info::LaunchInfo;
use crate::common::library::library::SequencingLibrary;
use crate::common::library::library_data::LibraryData;
use crate::common::library::library_fwd::LibraryType;
use crate::common::paired_info::distance_estimation_utils::{
    estimate_paired_distances, estimate_scaffolding_distances,
};
use crate::common::paired_info::paired_info::{PairedInfoIndex, UnclusteredPairedInfoIndex};
use crate::common::pipeline::assembly_context::AssemblyContext;
use crate::common::pipeline::graph_pack::GraphPack;
use crate::common::pipeline::stage::{AssemblyStage, SavesPolicy};

#[derive(Clone, Copy, Debug)]
pub struct DistanceEstimationConfig {
    pub distance_estimator: DistanceEstimatorConfig,
    pub smoothing_distance_estimator: SmoothingDistanceEstimatorConfig,
    pub max_repeat_length: usize,
    pub cluster_info: bool,
    pub preserve_raw_paired_index: bool,
}

impl DistanceEstimationConfig {
    pub fn from_info(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let missing = |key| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("missing configuration section: {key}"),
            )
        };
        let mut distance_estimator = DistanceEstimatorConfig::default();
        distance_estimator.load(base.child("de").ok_or_else(|| missing("de"))?, true)?;
        let mut config = Self {
            distance_estimator,
            smoothing_distance_estimator: SmoothingDistanceEstimatorConfig::from_info(
                base.child("ade").ok_or_else(|| missing("ade"))?,
            )?,
            max_repeat_length: base.get("max_repeat_length")?,
            cluster_info: base.get("pe.params.scaffolder.cluster_info")?,
            preserve_raw_paired_index: base.get("preserve_raw_paired_index")?,
        };
        for overlay in overlays {
            if let Some(tree) = overlay.child("de") {
                config.distance_estimator.load(tree, false)?;
            }
            if let Some(tree) = overlay.child("ade") {
                config.smoothing_distance_estimator =
                    SmoothingDistanceEstimatorConfig::from_info(tree)?;
            }
            if let Some(value) = overlay.get_optional("max_repeat_length")? {
                config.max_repeat_length = value;
            }
            if let Some(value) = overlay.get_optional("pe.params.scaffolder.cluster_info")? {
                config.cluster_info = value;
            }
            if let Some(value) = overlay.get_optional("preserve_raw_paired_index")? {
                config.preserve_raw_paired_index = value;
            }
        }
        Ok(config)
    }
}

type SequencingLib = SequencingLibrary<LibraryData>;

pub struct DistanceEstimationBase;

impl DistanceEstimationBase {
    pub fn run(
        &self,
        pack: &mut GraphPack,
        launch: &LaunchInfo,
        config: &DistanceEstimationConfig,
        run_estimate_paired_distances: impl Fn(
            &mut PairedInfoIndex,
            &Graph,
            &SequencingLib,
            &UnclusteredPairedInfoIndex,
            usize,
            &DistanceEstimatorConfig,
            usize,
        ),
        run_estimate_scaffolding_distances: impl Fn(
            &mut PairedInfoIndex,
            &Graph,
            &SequencingLib,
            &UnclusteredPairedInfoIndex,
            &SmoothingDistanceEstimatorConfig,
            &DistanceEstimatorConfig,
            usize,
        ),
    ) -> io::Result<()> {
        self.try_run(
            pack,
            launch,
            config,
            |clustered, graph, lib, paired, max_repeat, config, threads| {
                run_estimate_paired_distances(
                    clustered, graph, lib, paired, max_repeat, config, threads,
                );
                Ok(())
            },
            |scaffolding, graph, lib, paired, smoothing, config, threads| {
                run_estimate_scaffolding_distances(
                    scaffolding,
                    graph,
                    lib,
                    paired,
                    smoothing,
                    config,
                    threads,
                );
                Ok(())
            },
        )
    }

    pub fn try_run(
        &self,
        pack: &mut GraphPack,
        launch: &LaunchInfo,
        config: &DistanceEstimationConfig,
        run_estimate_paired_distances: impl Fn(
            &mut PairedInfoIndex,
            &Graph,
            &SequencingLib,
            &UnclusteredPairedInfoIndex,
            usize,
            &DistanceEstimatorConfig,
            usize,
        ) -> io::Result<()>,
        run_estimate_scaffolding_distances: impl Fn(
            &mut PairedInfoIndex,
            &Graph,
            &SequencingLib,
            &UnclusteredPairedInfoIndex,
            &SmoothingDistanceEstimatorConfig,
            &DistanceEstimatorConfig,
            usize,
        ) -> io::Result<()>,
    ) -> io::Result<()> {
        let libraries = launch.dataset.reads.libraries();
        if [
            pack.unclustered_indices.size(),
            pack.clustered_indices.size(),
            pack.scaffolding_indices.size(),
        ]
        .iter()
        .any(|&count| count < libraries.len())
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "graph pack paired-index library count mismatch",
            ));
        }
        let max_repeat_length = if launch.mode.is_metagenomic_pipeline() {
            usize::MAX
        } else {
            config.max_repeat_length
        };
        for (index, library) in libraries.iter().enumerate() {
            if library.library_type() != LibraryType::PairedEnd {
                continue;
            }

            if library.data().mean_insert_size != 0.0 {
                run_estimate_paired_distances(
                    &mut pack.clustered_indices[index],
                    &pack.graph,
                    library,
                    &pack.unclustered_indices[index],
                    max_repeat_length,
                    &config.distance_estimator,
                    launch.max_threads,
                )?;
                if config.cluster_info {
                    run_estimate_scaffolding_distances(
                        &mut pack.scaffolding_indices[index],
                        &pack.graph,
                        library,
                        &pack.unclustered_indices[index],
                        &config.smoothing_distance_estimator,
                        &config.distance_estimator,
                        launch.max_threads,
                    )?;
                }
            }

            if !config.preserve_raw_paired_index {
                pack.unclustered_indices[index].clear();
            }
        }
        Ok(())
    }
}

pub struct DistanceEstimation {
    preliminary: bool,
    config: DistanceEstimationConfig,
}

impl DistanceEstimation {
    pub fn new(preliminary: bool, config: DistanceEstimationConfig) -> Self {
        Self {
            preliminary,
            config,
        }
    }
}

impl AssemblyStage<AssemblyContext> for DistanceEstimation {
    fn name(&self) -> &str {
        if self.preliminary {
            "Preliminary Distance Estimation"
        } else {
            "Distance Estimation"
        }
    }

    fn id(&self) -> &str {
        if self.preliminary {
            "distance_estimation_preliminary"
        } else {
            "distance_estimation"
        }
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        DistanceEstimationBase.run(
            &mut context.pack,
            &context.launch,
            &self.config,
            estimate_paired_distances,
            estimate_scaffolding_distances,
        )
    }
}
