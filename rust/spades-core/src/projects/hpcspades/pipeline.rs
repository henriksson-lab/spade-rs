// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{fs, io, rc::Rc};

use crate::{
    common::{
        configs::{config_common::InfoTree, launch_info::PipelineType},
        pipeline::{assembly_context::AssemblyContext, stage::AssemblyStage},
        stages::construction::ConstructionConfig,
    },
    projects::spades::{
        distance_estimation::DistanceEstimationConfig,
        gap_closer::GapClosingConfig,
        pair_info_count::PairInfoCountConfig,
        pipeline::{AssemblyStageFactory, build_assembly_stages_with},
    },
};

use super::{
    distance_estimation_mpi::DistanceEstimationMpi,
    gap_closer_mpi::GapClosingMpi,
    mismatch_correction_mpi::MismatchCorrectionMpi,
    mpi::{
        pipeline::{mpi_stage::MpiStageManager, partask_mpi::World},
        stages::construction_mpi::construction_mpi,
    },
    pair_info_count_mpi::PairInfoCountMpi,
};

struct MpiStages {
    world: Rc<World>,
}

impl AssemblyStageFactory for MpiStages {
    fn construction(
        &self,
        params: ConstructionConfig,
        mode: PipelineType,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        construction_mpi(Rc::clone(&self.world), params, mode)
    }

    fn gap_closing(
        &self,
        id: &'static str,
        config: GapClosingConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        GapClosingMpi::new(Rc::clone(&self.world), id, config)
    }

    fn mismatch_correction(&self) -> impl AssemblyStage<AssemblyContext> + 'static {
        MismatchCorrectionMpi::new(Rc::clone(&self.world))
    }

    fn pair_info_count(
        &self,
        preliminary: bool,
        config: PairInfoCountConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        PairInfoCountMpi::new(Rc::clone(&self.world), preliminary, config)
    }

    fn distance_estimation(
        &self,
        preliminary: bool,
        config: DistanceEstimationConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        DistanceEstimationMpi::new(Rc::clone(&self.world), preliminary, config)
    }
}

pub fn assemble_genome(
    world: Rc<World>,
    context: &mut AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<()> {
    let factory = MpiStages {
        world: Rc::clone(&world),
    };
    let stages = world.agree(build_assembly_stages_with(
        context, base, overlays, &factory,
    ))?;
    world.agree(
        if world.master() && stages.saves_policy().enabled_any_checkpoint() {
            fs::create_dir_all(stages.saves_policy().saves_path())
        } else {
            Ok(())
        },
    )?;

    let entry = context.launch.entry_point.clone();
    MpiStageManager::from_stage_manager(Rc::clone(&world), stages).run(context, Some(&entry))?;
    world.agree(if world.master() {
        context
            .launch
            .dataset
            .write_lib_data(&context.launch.output_dir.join("final"))
    } else {
        Ok(())
    })
}
