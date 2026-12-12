use std::process::ExitCode;

use spades_core::projects::pathracer::align_kmers;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        align_kmers::USAGE,
        align_kmers::process_cmdline,
        |cfg| align_kmers::align_kmers_main(&cfg),
    )
}
