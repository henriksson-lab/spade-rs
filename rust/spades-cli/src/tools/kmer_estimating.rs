use std::process::ExitCode;

use spades_core::projects::spades_tools::kmer_estimating;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        kmer_estimating::USAGE,
        kmer_estimating::process_cmdline,
        kmer_estimating::run,
    )
}
