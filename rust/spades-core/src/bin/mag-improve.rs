use std::process::ExitCode;

use spades_core::projects::{cds_subgraphs::mag_improve, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(
        mag_improve::USAGE,
        mag_improve::process_cmdline,
        mag_improve::run,
    )
}
