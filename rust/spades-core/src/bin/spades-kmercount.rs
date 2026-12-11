use std::process::ExitCode;

use spades_core::projects::spades_tools::{kmercount, run_cli};

fn main() -> ExitCode {
    run_cli(kmercount::USAGE, kmercount::process_cmdline, kmercount::run)
}
