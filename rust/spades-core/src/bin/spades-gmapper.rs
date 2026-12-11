use std::process::ExitCode;

use spades_core::projects::spades_tools::{gmapper, run_cli};

fn main() -> ExitCode {
    run_cli(gmapper::USAGE, gmapper::process_cmdline, gmapper::run)
}
