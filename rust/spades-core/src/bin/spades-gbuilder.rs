use std::process::ExitCode;

use spades_core::projects::spades_tools::{gbuilder, run_cli};

fn main() -> ExitCode {
    run_cli(gbuilder::USAGE, gbuilder::process_cmdline, gbuilder::run)
}
