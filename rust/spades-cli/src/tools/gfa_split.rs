use std::process::ExitCode;

use spades_core::projects::spades_tools::gfa_split;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        gfa_split::USAGE,
        gfa_split::process_cmdline,
        gfa_split::run,
    )
}
