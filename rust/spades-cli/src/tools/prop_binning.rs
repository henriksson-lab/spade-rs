use std::process::ExitCode;

use spades_core::projects::mts::prop_binning;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_mts(
        args,
        prop_binning::USAGE,
        prop_binning::process_cmdline,
        prop_binning::run,
    )
}
