use std::process::ExitCode;

use spades_core::projects::spades_tools::{gfa_split, run_cli};

fn main() -> ExitCode {
    run_cli(gfa_split::USAGE, gfa_split::process_cmdline, gfa_split::run)
}
