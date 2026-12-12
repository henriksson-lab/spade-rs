use std::process::ExitCode;

use spades_core::projects::cds_subgraphs::mag_improve;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        mag_improve::USAGE,
        mag_improve::process_cmdline,
        mag_improve::run,
    )
}
