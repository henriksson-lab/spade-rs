use std::process::ExitCode;

use spades_core::projects::pathracer::open_event_graph;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        open_event_graph::USAGE,
        open_event_graph::process_cmdline,
        |cfg| open_event_graph::open_event_graph(&cfg),
    )
}
