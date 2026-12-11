use std::process::ExitCode;

use spades_core::projects::{pathracer::align_kmers, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(align_kmers::USAGE, align_kmers::process_cmdline, |cfg| {
        align_kmers::align_kmers_main(&cfg)
    })
}
