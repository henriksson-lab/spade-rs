use std::process::ExitCode;

use spades_core::projects::spades_tools::{read_filter, run_cli};

fn main() -> ExitCode {
    run_cli(
        read_filter::USAGE,
        read_filter::process_cmdline,
        read_filter::run,
    )
}
