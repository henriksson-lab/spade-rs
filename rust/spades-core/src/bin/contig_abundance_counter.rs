use std::process::ExitCode;

use spades_core::projects::mts::{contig_abundance_counter, run_cli};

fn main() -> ExitCode {
    run_cli(
        contig_abundance_counter::USAGE,
        contig_abundance_counter::process_cmdline,
        contig_abundance_counter::run,
    )
}
