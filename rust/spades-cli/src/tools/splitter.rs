use std::process::ExitCode;

use spades_core::projects::splitter::main::{USAGE, process_cmdline, run};

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    let config = match process_cmdline(args) {
        Ok(Some(config)) => config,
        Ok(None) => {
            println!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        Err(error) => {
            eprintln!("{error}\n{USAGE}");
            return ExitCode::FAILURE;
        }
    };
    match run(config) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
