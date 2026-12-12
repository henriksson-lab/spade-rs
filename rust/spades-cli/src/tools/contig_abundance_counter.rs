use std::process::ExitCode;

use spades_core::projects::mts::contig_abundance_counter;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_mts(
        args,
        contig_abundance_counter::USAGE,
        contig_abundance_counter::process_cmdline,
        contig_abundance_counter::run,
    )
}
