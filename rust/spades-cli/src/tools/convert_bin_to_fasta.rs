use std::process::ExitCode;

use spades_core::projects::spades_tools::convert_bin_to_fasta;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        convert_bin_to_fasta::USAGE,
        convert_bin_to_fasta::process_cmdline,
        convert_bin_to_fasta::run,
    )
}
