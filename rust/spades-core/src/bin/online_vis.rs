use std::io::{self, IsTerminal};
use std::path::Path;
use std::process::ExitCode;

use spades_core::projects::online_vis;

fn main() -> ExitCode {
    let Some(config) = std::env::args_os().nth(1) else {
        eprintln!("Usage: online_vis <config.info>");
        return ExitCode::FAILURE;
    };
    let input = io::stdin();
    let output = io::stdout();
    let interactive = input.is_terminal() && output.is_terminal();
    match online_vis::run(
        Path::new(&config),
        &mut input.lock(),
        &mut output.lock(),
        interactive,
    ) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("Exception caught {error}");
            ExitCode::from(libc::EINTR as u8)
        }
    }
}
