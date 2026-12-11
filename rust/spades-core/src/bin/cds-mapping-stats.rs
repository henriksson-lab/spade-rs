use std::process::ExitCode;

use spades_core::projects::{cds_subgraphs::stats, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(stats::USAGE, stats::process_cmdline, stats::run)
}
