use std::process::ExitCode;

use spades_core::projects::spades_tools::{convert_bin_to_fasta, run_cli};

fn main() -> ExitCode {
    run_cli(
        convert_bin_to_fasta::USAGE,
        convert_bin_to_fasta::process_cmdline,
        convert_bin_to_fasta::run,
    )
}
