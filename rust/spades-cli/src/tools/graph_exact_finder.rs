use std::process::ExitCode;

use spades_core::projects::pathracer::graph_exact_finder;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        graph_exact_finder::USAGE,
        graph_exact_finder::process_cmdline,
        graph_exact_finder::run,
    )
}
