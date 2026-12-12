use std::process::ExitCode;

use spades_core::projects::cds_subgraphs::unitig_coverage;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        unitig_coverage::USAGE,
        unitig_coverage::process_cmdline,
        unitig_coverage::run,
    )
}
