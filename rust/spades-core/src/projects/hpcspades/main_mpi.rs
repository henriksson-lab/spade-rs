// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::PathBuf, rc::Rc, time::Instant};

use crate::{
    common::utils::{memory_limit::limit_memory, perf::timetracer::TimeTraceProfiler},
    include::k_range::MAX_K,
    projects::spades::main::IterationConfig,
};

use super::{mpi::pipeline::partask_mpi::World, pipeline::assemble_genome};

pub fn run(world: Rc<World>, paths: &[PathBuf]) -> io::Result<()> {
    let started = Instant::now();
    let config = world.agree(IterationConfig::load(paths))?;
    let memory_limit = world.agree(config.launch.max_memory.checked_mul(1 << 30).ok_or_else(
        || {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "memory limit exceeded platform range",
            )
        },
    ))?;
    #[cfg(target_os = "linux")]
    world.agree(preflight_memory_limit(memory_limit))?;
    world.agree(limit_memory(memory_limit))?;
    let trace_granularity = world.agree(time_trace_granularity(&config))?;

    if world.master() {
        for path in paths {
            eprintln!("Loaded config from {}", path.display());
        }
        eprintln!("hpcSPAdes");
        eprintln!("Maximum k-mer length: {MAX_K}");
        eprintln!(
            "Assembling dataset ({}) with K={}",
            config.launch.dataset_file.display(),
            config.launch.k,
        );
        eprintln!("Maximum # of threads to use: {}", config.launch.max_threads);
        if trace_granularity.is_some() {
            eprintln!("Time tracing is enabled");
        }
    }

    let (mut context, base, overlays) = world.agree(config.create_context())?;
    let profiler =
        trace_granularity.map(|granularity| Rc::new(TimeTraceProfiler::new(granularity)));
    let previous_profiler = world.replace_time_profiler(profiler.clone());
    let assembly = {
        let _scope = world.time_trace_scope("spades", "");
        assemble_genome(Rc::clone(&world), &mut context, &base, &overlays)
    };
    world.replace_time_profiler(previous_profiler);
    if let Some(profiler) = profiler {
        let rank = world.world_rank();
        let k = context.launch.k;
        let destination = context
            .launch
            .output_dir
            .join(format!("spades_time_trace_{k}_{rank}.json"));
        if let Err(error) = profiler.write(&destination) {
            eprintln!("{}: {error}", destination.display());
        }
    }
    assembly?;

    if world.master() {
        eprintln!("SPAdes finished");
        let seconds = started.elapsed().as_secs();
        eprintln!(
            "Assembling time: {} hours {} minutes {} seconds",
            seconds / 3600,
            seconds / 60 % 60,
            seconds % 60,
        );
    }
    Ok(())
}

#[cfg(target_os = "linux")]
fn preflight_memory_limit(requested: usize) -> io::Result<()> {
    // MPI initialization can map substantial virtual address space before the
    // launcher applies its limit. Check while every rank can still allocate
    // enough memory to report an error through the communicator.
    let live_bytes = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            let value = status
                .lines()
                .find_map(|line| line.strip_prefix("VmSize:"))?;
            let kib = value
                .split_ascii_whitespace()
                .next()?
                .parse::<usize>()
                .ok()?;
            kib.checked_mul(1024)
        });
    let Some(live_bytes) = live_bytes else {
        return Ok(());
    };

    let mut limits = std::mem::MaybeUninit::uninit();
    // SAFETY: getrlimit initializes the supplied object on success.
    let limits = unsafe {
        if libc::getrlimit(libc::RLIMIT_AS, limits.as_mut_ptr()) != 0 {
            return Err(io::Error::last_os_error());
        }
        limits.assume_init()
    };
    let hard_cap = usize::try_from(limits.rlim_max).unwrap_or(usize::MAX);
    let effective = requested.min(hard_cap);
    if effective <= live_bytes {
        const MIB: usize = 1 << 20;
        return Err(io::Error::new(
            io::ErrorKind::OutOfMemory,
            format!(
                "MPI already maps {} MiB of virtual address space. The effective memory limit is {} MiB (requested {} MiB).",
                live_bytes.div_ceil(MIB),
                effective / MIB,
                requested / MIB,
            ),
        ));
    }
    Ok(())
}

fn time_trace_granularity(config: &IterationConfig) -> io::Result<Option<u64>> {
    let mut enabled = false;
    let mut granularity = 500;
    for tree in std::iter::once(&config.base).chain(&config.overlays) {
        if let Some(value) = tree.get_optional("time_tracer.time_tracer_enabled")? {
            enabled = value;
        }
        if let Some(value) = tree.get_optional("time_tracer.granularity")? {
            granularity = value;
        }
    }
    Ok((enabled || config.launch.developer_mode).then_some(granularity))
}
