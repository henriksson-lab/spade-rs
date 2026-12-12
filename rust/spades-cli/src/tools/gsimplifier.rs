use std::process::ExitCode;

use spades_core::projects::spades_tools::gsimplifier;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        gsimplifier::USAGE,
        gsimplifier::process_cmdline,
        gsimplifier::run,
    )
}
