use std::process::ExitCode;

use spades_core::projects::mts::{prop_binning, run_cli};

fn main() -> ExitCode {
    run_cli(
        prop_binning::USAGE,
        prop_binning::process_cmdline,
        prop_binning::run,
    )
}
