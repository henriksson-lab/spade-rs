use std::process::ExitCode;

use spades_core::projects::spades_tools::{gsimplifier, run_cli};

fn main() -> ExitCode {
    run_cli(
        gsimplifier::USAGE,
        gsimplifier::process_cmdline,
        gsimplifier::run,
    )
}
