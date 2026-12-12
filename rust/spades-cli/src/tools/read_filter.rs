use std::process::ExitCode;

use spades_core::projects::spades_tools::read_filter;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        read_filter::USAGE,
        read_filter::process_cmdline,
        read_filter::run,
    )
}
