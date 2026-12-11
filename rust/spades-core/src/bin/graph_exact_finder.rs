use std::process::ExitCode;

use spades_core::projects::{pathracer::graph_exact_finder, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(
        graph_exact_finder::USAGE,
        graph_exact_finder::process_cmdline,
        graph_exact_finder::run,
    )
}
