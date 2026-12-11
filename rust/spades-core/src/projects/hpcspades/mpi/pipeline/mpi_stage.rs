// Copyright (c) 2018 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, rc::Rc};

use crate::common::{
    configs::launch_info::Dataset,
    io::{
        binary::{Serializer, graph_pack::FullPackIo},
        dataset_support::read_converter::convert_if_needed_with_threads,
        reads::file_read_flags::FileReadFlags,
    },
    pipeline::{
        assembly_context::AssemblyContext,
        graph_pack::GraphPack,
        stage::{AssemblyStage, SavesPolicy, StageManager, StagePhase, save_stage_if_enabled},
    },
};

use super::{broadcast_stream::transfer, partask_mpi::World};

const SYNC_MARKER: usize = 0xDEADBEEF;

fn read_marker(input: &mut impl io::Read) -> io::Result<()> {
    if usize::read(input)? != SYNC_MARKER {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid MPI graph pack marker",
        ));
    }
    Ok(())
}

pub fn sync_world(world: &World, context: &mut AssemblyContext) -> io::Result<()> {
    let role = if world.master() { "master" } else { "worker" };
    let _scope = world.time_trace_scope("sync world", role);
    let mut received = None;
    transfer(
        world,
        0,
        |output| {
            FullPackIo::default().bin_write(output, &context.pack)?;
            SYNC_MARKER.write(output)?;
            context.launch.dataset.bin_write(output)?;
            SYNC_MARKER.write(output)?;
            context.launch.use_single_reads.write(output)
        },
        |input| {
            let peers = &context.pack;
            let reference = &context.launch.dataset.reference_genome;
            let mut pack =
                GraphPack::new(peers.k(), peers.workdir(), reference, peers.options(), true);
            FullPackIo::default().bin_read(input, &mut pack)?;
            read_marker(input)?;
            let mut dataset = Dataset::default();
            dataset.bin_read(input)?;
            read_marker(input)?;
            let use_single_reads = bool::read(input)?;
            received = Some((pack, dataset, use_single_reads));
            Ok(())
        },
    )?;
    if let Some((pack, mut dataset, use_single_reads)) = received {
        dataset.reference_genome = std::mem::take(&mut context.launch.dataset.reference_genome);
        context.pack = pack;
        context.launch.dataset = dataset;
        context.launch.use_single_reads = use_single_reads;
    }
    Ok(())
}

fn prepare_distributed_section(world: &World, context: &mut AssemblyContext) -> io::Result<()> {
    world.critical_ordered(|| {
        if world.worker() {
            convert_if_needed_with_threads(
                &mut context.launch.dataset.reads,
                FileReadFlags::default(),
                None,
                context.launch.max_threads,
            )?;
        }
        Ok(())
    })?;
    sync_world(world, context)
}

/// Runs serial stages on rank zero and distributed stages on the entire world.
pub struct MpiStageManager {
    serial: StageManager<AssemblyContext>,
    world: Rc<World>,
}

impl MpiStageManager {
    pub fn new(world: Rc<World>, policy: SavesPolicy) -> Self {
        Self::from_stage_manager(world, StageManager::new(policy))
    }

    pub fn from_stage_manager(world: Rc<World>, serial: StageManager<AssemblyContext>) -> Self {
        Self { serial, world }
    }

    pub fn add(&mut self, stage: impl AssemblyStage<AssemblyContext> + 'static) -> &mut Self {
        self.serial.add(stage);
        self
    }

    pub fn master(&self) -> bool {
        self.world.master()
    }

    pub fn worker(&self) -> bool {
        self.world.worker()
    }

    pub fn run(
        &mut self,
        context: &mut AssemblyContext,
        start_from: Option<&str>,
    ) -> io::Result<()> {
        let world = &self.world;
        let mut start = world.agree(if world.master() {
            let _scope = world.time_trace_scope("prepare pipeline", "");
            self.serial.prepare_run(context, start_from)
        } else {
            Ok(0)
        })?;
        world.broadcast(&mut start, 0)?;

        let policy = self.serial.saves_policy().clone();
        let mut previous_distributed = start == 0;
        for (index, stage) in self.serial.stages_mut().iter_mut().enumerate() {
            if index < start && !stage.run_on_load() {
                continue;
            }

            let distributed = stage.distributed();
            let role = if !distributed {
                "non-distributed"
            } else if world.master() {
                "master"
            } else {
                "worker"
            };
            if distributed && !previous_distributed {
                prepare_distributed_section(world, context)?;
            }

            let name = stage.name().to_owned();
            if distributed || world.master() {
                eprintln!("STAGE == {name} (id: {})", stage.id());
            }
            world.agree(if distributed || world.master() {
                let _scope = world.time_trace_scope("prepare", &name);
                stage.prepare(context, start_from)
            } else {
                Ok(())
            })?;
            let entry = if index < start { None } else { start_from };
            world.agree(if distributed || world.master() {
                let _scope = world.time_trace_scope(&name, role);
                stage.run(context, entry, &policy)
            } else {
                Ok(())
            })?;
            world.agree(if world.master() && index >= start {
                let _scope = world.time_trace_scope("save", &name);
                save_stage_if_enabled(stage.as_ref(), context, &policy)
            } else {
                Ok(())
            })?;

            if distributed || !stage.constant() {
                previous_distributed = distributed;
            }
        }
        Ok(())
    }
}

type Initialize<S> = dyn FnMut(&mut AssemblyContext, Option<&str>) -> io::Result<S>;
type Finalize<S> = dyn FnMut(&mut AssemblyContext, S) -> io::Result<()>;

/// An MPI stage with per-rank storage and a mix of serial and distributed phases.
pub struct MpiCompositeStage<S> {
    world: Rc<World>,
    name: String,
    id: String,
    init: Box<Initialize<S>>,
    fini: Box<Finalize<S>>,
    phases: Vec<Box<dyn StagePhase<AssemblyContext, S>>>,
}

impl<S> MpiCompositeStage<S> {
    pub fn new(
        world: Rc<World>,
        name: impl Into<String>,
        id: impl Into<String>,
        init: impl FnMut(&mut AssemblyContext, Option<&str>) -> io::Result<S> + 'static,
        fini: impl FnMut(&mut AssemblyContext, S) -> io::Result<()> + 'static,
    ) -> Self {
        Self {
            world,
            name: name.into(),
            id: id.into(),
            init: Box::new(init),
            fini: Box::new(fini),
            phases: Vec::new(),
        }
    }

    pub fn add(&mut self, phase: impl StagePhase<AssemblyContext, S> + 'static) -> &mut Self {
        self.phases.push(Box::new(phase));
        self
    }

    pub fn phases(&self) -> &[Box<dyn StagePhase<AssemblyContext, S>>] {
        &self.phases
    }
}

impl<S> AssemblyStage<AssemblyContext> for MpiCompositeStage<S> {
    fn name(&self) -> &str {
        &self.name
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
        started_from: Option<&str>,
        policy: &SavesPolicy,
    ) -> io::Result<()> {
        let world = &self.world;
        let mut storage = world.agree((self.init)(context, started_from))?;
        let mut start = 0;
        if let Some((stage_id, phase_id)) = started_from.and_then(|id| id.split_once(':'))
            && stage_id == self.id
        {
            start = self
                .phases
                .iter()
                .position(|phase| phase.id() == phase_id)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid start stage / phase: {stage_id}:{phase_id}"),
                    )
                })?;
            if start > 0 {
                let _scope = world.time_trace_scope("load phase", &self.id);
                let previous = &mut self.phases[start - 1];
                let phase_name = format!("{}:{}", self.id, previous.id());
                world.agree(previous.load(
                    context,
                    &mut storage,
                    policy.load_path(),
                    &phase_name,
                ))?;
            }
        }

        let mut previous_distributed = true;
        for phase in &mut self.phases[start..] {
            let distributed = phase.distributed();
            let role = if !distributed {
                "non-distributed"
            } else if world.master() {
                "master"
            } else {
                "worker"
            };
            if distributed && !previous_distributed {
                prepare_distributed_section(world, context)?;
            }

            let name = phase.name().to_owned();
            if distributed || world.master() {
                eprintln!("PROCEDURE == {name}");
            }
            world.agree(if distributed || world.master() {
                let _scope = world.time_trace_scope(&name, role);
                phase.run(context, &mut storage, started_from)
            } else {
                Ok(())
            })?;
            world.agree(if world.master() && policy.enabled_checkpoints(&self.id) {
                let id = format!("{}:{}", self.id, phase.id());
                let _scope = world.time_trace_scope("save phase", &id);
                phase.save(context, &storage, policy.saves_path(), &id)
            } else {
                Ok(())
            })?;
            previous_distributed = distributed;
        }
        world.agree((self.fini)(context, storage))
    }
}
