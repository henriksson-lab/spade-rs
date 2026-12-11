use std::process::ExitCode;

use spades_core::projects::{spades_tools::run_cli, spaligner::align_longreads};

fn main() -> ExitCode {
    run_cli(
        align_longreads::USAGE,
        align_longreads::process_cmdline,
        align_longreads::run,
    )
}
