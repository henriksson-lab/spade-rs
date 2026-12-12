use std::process::ExitCode;

use spades_core::{
    common::utils::memory_limit::limit_memory, projects::pathracer::main as pathracer,
};

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(args, pathracer::USAGE, pathracer::process_cmdline, |cfg| {
        if let Err(error) = limit_memory(cfg.memory.saturating_mul(1 << 30)) {
            if !cfg.quiet {
                eprintln!("Failed to set virtual memory limit: {error}");
            }
        }
        pathracer::pathracer_main(&cfg)
    })
}
