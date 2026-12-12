use std::process::ExitCode;

use spades_core::projects::spades_tools::gmapper;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(args, gmapper::USAGE, gmapper::process_cmdline, gmapper::run)
}
