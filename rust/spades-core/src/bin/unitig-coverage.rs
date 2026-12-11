use std::process::ExitCode;

use spades_core::projects::{cds_subgraphs::unitig_coverage, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(
        unitig_coverage::USAGE,
        unitig_coverage::process_cmdline,
        unitig_coverage::run,
    )
}
