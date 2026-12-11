use std::process::ExitCode;

use spades_core::projects::{spades_tools::run_cli, spaligner::form_truealignments};

fn main() -> ExitCode {
    run_cli(
        form_truealignments::USAGE,
        form_truealignments::process_cmdline,
        form_truealignments::run,
    )
}
