use std::process::ExitCode;

use spades_core::projects::spaligner::align_longreads;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    super::run_cli(
        args,
        align_longreads::USAGE,
        align_longreads::process_cmdline,
        align_longreads::run,
    )
}
