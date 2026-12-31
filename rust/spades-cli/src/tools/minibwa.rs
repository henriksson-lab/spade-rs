use std::io::{self, Write};
use std::process::ExitCode;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    if super::is_help(&args) {
        println!("Usage: spades minibwa index [-t THREADS] <reference.fasta> [prefix]");
        return ExitCode::SUCCESS;
    }
    let Some(argv) = super::utf8_args("minibwa", args) else {
        return ExitCode::FAILURE;
    };
    if argv.get(1).map(String::as_str) != Some("index") {
        eprintln!("Usage: spades minibwa index [-t THREADS] <reference.fasta> [prefix]");
        return ExitCode::FAILURE;
    }
    let (status, message) = minibwa_rs::index::main_index(&argv[1..]);
    // The message can hold file names that are not UTF-8.
    let written = if status == 0 {
        io::stdout().write_all(&message)
    } else {
        io::stderr().write_all(&message)
    };
    if written.is_err() {
        return ExitCode::FAILURE;
    }
    ExitCode::from(status as u8)
}
