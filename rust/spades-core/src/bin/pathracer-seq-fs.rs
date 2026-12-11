use std::process::ExitCode;

use spades_core::{
    common::utils::memory_limit::limit_memory,
    projects::{pathracer::pathracer_seq_fs, spades_tools::run_cli},
};

fn main() -> ExitCode {
    run_cli(
        pathracer_seq_fs::USAGE,
        pathracer_seq_fs::process_cmdline_seq_fs,
        |cfg| {
            if let Err(error) = limit_memory(cfg.memory.saturating_mul(1 << 30)) {
                if !cfg.quiet {
                    eprintln!("Failed to set virtual memory limit: {error}");
                }
            }
            pathracer_seq_fs::align_fs(&cfg)
        },
    )
}
