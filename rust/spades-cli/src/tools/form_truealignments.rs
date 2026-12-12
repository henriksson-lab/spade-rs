use std::process::ExitCode;

use spades_core::projects::spaligner::form_truealignments;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        form_truealignments::USAGE,
        form_truealignments::process_cmdline,
        form_truealignments::run,
    )
}
