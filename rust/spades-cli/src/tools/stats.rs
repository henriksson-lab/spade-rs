use std::process::ExitCode;

use spades_core::projects::mts::stats;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_mts(args, stats::USAGE, stats::process_cmdline, stats::run)
}
