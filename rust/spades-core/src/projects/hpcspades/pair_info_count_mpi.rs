// Copyright (c) 2015-2021 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, rc::Rc};

use crate::{
    common::pipeline::{
        assembly_context::AssemblyContext,
        stage::{AssemblyStage, SavesPolicy},
    },
    projects::spades::pair_info_count::{PairInfoCount, PairInfoCountConfig},
};

use super::mpi::{
    alignment::sequence_mapper_notifier_mpi::MapLibFuncMpi, pipeline::partask_mpi::World,
};

pub struct PairInfoCountMpi {
    world: Rc<World>,
    stage: PairInfoCount,
}

impl PairInfoCountMpi {
    pub fn new(world: Rc<World>, preliminary: bool, config: PairInfoCountConfig) -> Self {
        Self {
            world,
            stage: PairInfoCount::new(preliminary, config),
        }
    }
}

impl AssemblyStage<AssemblyContext> for PairInfoCountMpi {
    fn name(&self) -> &str {
        self.stage.name()
    }

    fn id(&self) -> &str {
        self.stage.id()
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
        let threads = context.launch.max_threads.max(1);
        let readers = self.world.overall_num_threads(threads)?;
        let map = MapLibFuncMpi::new(&self.world).with_threads(threads);
        self.stage.execute(context, &map, readers)
    }
}
