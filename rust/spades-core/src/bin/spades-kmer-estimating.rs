use std::process::ExitCode;

use spades_core::projects::spades_tools::{kmer_estimating, run_cli};

fn main() -> ExitCode {
    run_cli(
        kmer_estimating::USAGE,
        kmer_estimating::process_cmdline,
        kmer_estimating::run,
    )
}
