use std::process::ExitCode;

use spades_core::projects::binspreader::binning_refiner;
use spades_core::projects::spades_tools::run_cli;

fn main() -> ExitCode {
    run_cli(
        binning_refiner::USAGE,
        binning_refiner::process_cmdline,
        binning_refiner::run,
    )
}
