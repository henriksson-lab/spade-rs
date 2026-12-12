use std::process::ExitCode;

use spades_core::projects::cds_subgraphs::stats;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(args, stats::USAGE, stats::process_cmdline, stats::run)
}
