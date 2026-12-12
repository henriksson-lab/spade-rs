use std::{io, path::PathBuf, process::ExitCode};

use spades_core::{
    common::utils::memory_limit::limit_memory,
    projects::spades::{main::IterationConfig, pipeline::assemble_genome},
};

fn run(args: super::ToolArgs) -> io::Result<()> {
    let paths: Vec<_> = args.map(PathBuf::from).collect();
    let config = IterationConfig::load(&paths)?;
    let memory_limit = config
        .launch
        .max_memory
        .checked_mul(1 << 30)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "memory limit exceeded platform range",
            )
        })?;
    limit_memory(memory_limit)?;
    eprintln!(
        "Assembling dataset ({}) with K={}",
        config.launch.dataset_file.display(),
        config.launch.k
    );
    let (mut context, base, overlays) = config.create_context()?;
    assemble_genome(&mut context, &base, &overlays)?;
    eprintln!("SPAdes finished");
    Ok(())
}

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    if super::is_help(&args) {
        println!("Usage: spades core <config.info> [overlay.info ...]");
        return ExitCode::SUCCESS;
    }
    match run(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("SPAdes: {error}");
            ExitCode::from(libc::EINTR as u8)
        }
    }
}
