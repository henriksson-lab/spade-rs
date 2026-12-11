use std::process::ExitCode;

use spades_core::projects::{pathracer::open_event_graph, spades_tools::run_cli};

fn main() -> ExitCode {
    run_cli(
        open_event_graph::USAGE,
        open_event_graph::process_cmdline,
        |cfg| open_event_graph::open_event_graph(&cfg),
    )
}
