use std::process::ExitCode;

use spades_core::projects::mts::{run_cli, stats};

fn main() -> ExitCode {
    run_cli(stats::USAGE, stats::process_cmdline, stats::run)
}
