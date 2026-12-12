use std::process::ExitCode;

use spades_core::projects::spades_tools::kmercount;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        kmercount::USAGE,
        kmercount::process_cmdline,
        kmercount::run,
    )
}
