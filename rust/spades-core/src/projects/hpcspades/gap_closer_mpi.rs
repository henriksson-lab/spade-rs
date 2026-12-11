// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, rc::Rc};

use crate::{
    common::{
        alignment::sequence_mapper_notifier::MapLibBase,
        assembly_graph::stats::picture_dump::InfoPrinterPos,
        pipeline::{
            assembly_context::AssemblyContext,
            stage::{AssemblyStage, SavesPolicy},
        },
    },
    projects::spades::gap_closer::{GapClosingBase, GapClosingConfig},
};

use super::mpi::{
    alignment::sequence_mapper_notifier_mpi::MapLibFuncMpi, pipeline::partask_mpi::World,
};

pub struct GapClosingMpi {
    world: Rc<World>,
    id: String,
    config: GapClosingConfig,
}

impl GapClosingMpi {
    pub fn new(world: Rc<World>, id: impl Into<String>, config: GapClosingConfig) -> Self {
        Self {
            world,
            id: id.into(),
            config,
        }
    }
}

impl AssemblyStage<AssemblyContext> for GapClosingMpi {
    fn name(&self) -> &str {
        "Gap Closer (parmap)"
    }

    fn id(&self) -> &str {
        &self.id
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
        let local_threads = context.launch.max_threads.max(1);
        let base = GapClosingBase {
            num_readers: self.world.overall_num_threads(local_threads)?,
        };
        // Write shared diagnostics on rank zero and propagate failures before mapping.
        self.world.agree(if self.world.master() {
            context.print_detail(InfoPrinterPos::BeforeFirstGapCloser)
        } else {
            Ok(())
        })?;
        let map = MapLibFuncMpi::new(&self.world).with_threads(local_threads);
        base.execute_with_mapper(
            context,
            self.config,
            &map,
            |listener, mapper, streams, _| map.map_paired_seq(&[listener], mapper, streams),
        )
    }
}
