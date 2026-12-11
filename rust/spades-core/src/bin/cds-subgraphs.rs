use std::process::ExitCode;

use spades_core::projects::{cds_subgraphs::cds_subgraphs, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(
        cds_subgraphs::USAGE,
        cds_subgraphs::process_cmdline,
        cds_subgraphs::run,
    )
}
