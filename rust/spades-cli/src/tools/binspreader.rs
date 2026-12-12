use std::process::ExitCode;

use spades_core::projects::binspreader::binning_refiner;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        binning_refiner::USAGE,
        binning_refiner::process_cmdline,
        binning_refiner::run,
    )
}
