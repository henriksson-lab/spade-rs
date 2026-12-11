// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, rc::Rc};

use crate::{
    common::pipeline::{
        assembly_context::AssemblyContext,
        graph_pack_helpers::ensure_basic_mapping,
        stage::{AssemblyStage, SavesPolicy},
    },
    projects::spades::mismatch_correction::MismatchShallNotPass,
};

use super::mpi::{
    alignment::sequence_mapper_notifier_mpi::MapLibFuncMpi, pipeline::partask_mpi::World,
};

pub struct MismatchCorrectionMpi {
    world: Rc<World>,
}

impl MismatchCorrectionMpi {
    pub fn new(world: Rc<World>) -> Self {
        Self { world }
    }
}

impl AssemblyStage<AssemblyContext> for MismatchCorrectionMpi {
    fn name(&self) -> &str {
        "Mismatch Correction"
    }

    fn id(&self) -> &str {
        "mismatch_correction"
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
        self.world
            .agree(ensure_basic_mapping(&mut context.pack, true))?;
        let local_threads = context.launch.max_threads.max(1);
        let num_readers = self.world.overall_num_threads(local_threads)?;
        let map = MapLibFuncMpi::new(&self.world).with_threads(local_threads);
        let corrected = MismatchShallNotPass::new(&map, 2.0, num_readers)
            .parallel_stop_all_mismatches(context, 1)?;
        if self.world.master() {
            eprintln!("Corrected {corrected} nucleotides");
        }
        Ok(())
    }
}
