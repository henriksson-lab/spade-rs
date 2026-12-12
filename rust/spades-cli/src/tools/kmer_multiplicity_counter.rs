use std::process::ExitCode;

use spades_core::projects::mts::kmer_multiplicity_counter;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_mts(
        args,
        kmer_multiplicity_counter::USAGE,
        kmer_multiplicity_counter::process_cmdline,
        kmer_multiplicity_counter::run,
    )
}
