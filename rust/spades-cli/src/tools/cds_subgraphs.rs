use std::process::ExitCode;

use spades_core::projects::cds_subgraphs::cds_subgraphs;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        cds_subgraphs::USAGE,
        cds_subgraphs::process_cmdline,
        cds_subgraphs::run,
    )
}
