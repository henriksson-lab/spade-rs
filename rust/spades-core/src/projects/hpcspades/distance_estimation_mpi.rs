// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, rc::Rc};

use crate::{
    common::pipeline::{
        assembly_context::AssemblyContext,
        stage::{AssemblyStage, SavesPolicy},
    },
    projects::spades::distance_estimation::{
        DistanceEstimation, DistanceEstimationBase, DistanceEstimationConfig,
    },
};

use super::mpi::{
    paired_info::distance_estimation_utils::{
        estimate_paired_distances_mpi, estimate_scaffolding_distances_mpi,
    },
    pipeline::partask_mpi::World,
};

pub struct DistanceEstimationMpi {
    world: Rc<World>,
    config: DistanceEstimationConfig,
    stage: DistanceEstimation,
}

impl DistanceEstimationMpi {
    pub fn new(world: Rc<World>, preliminary: bool, config: DistanceEstimationConfig) -> Self {
        Self {
            world,
            config,
            stage: DistanceEstimation::new(preliminary, config),
        }
    }
}

impl AssemblyStage<AssemblyContext> for DistanceEstimationMpi {
    fn name(&self) -> &str {
        <DistanceEstimation as AssemblyStage<AssemblyContext>>::name(&self.stage)
    }

    fn id(&self) -> &str {
        <DistanceEstimation as AssemblyStage<AssemblyContext>>::id(&self.stage)
    }

    fn distributed(&self) -> bool {
        true
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        DistanceEstimationBase.try_run(
            &mut context.pack,
            &context.launch,
            &self.config,
            |clustered, graph, lib, paired, max_repeat, config, threads| {
                estimate_paired_distances_mpi(
                    &self.world,
                    clustered,
                    graph,
                    lib,
                    paired,
                    max_repeat,
                    config,
                    threads,
                )
            },
            |scaffolding, graph, lib, paired, smoothing, config, threads| {
                estimate_scaffolding_distances_mpi(
                    &self.world,
                    scaffolding,
                    graph,
                    lib,
                    paired,
                    smoothing,
                    config,
                    threads,
                )
            },
        )
    }
}
