use std::process::ExitCode;

use spades_core::projects::mts::{kmer_multiplicity_counter, run_cli};

fn main() -> ExitCode {
    run_cli(
        kmer_multiplicity_counter::USAGE,
        kmer_multiplicity_counter::process_cmdline,
        kmer_multiplicity_counter::run,
    )
}
