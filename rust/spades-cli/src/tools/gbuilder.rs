use std::process::ExitCode;

use spades_core::projects::spades_tools::gbuilder;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        gbuilder::USAGE,
        gbuilder::process_cmdline,
        gbuilder::run,
    )
}
