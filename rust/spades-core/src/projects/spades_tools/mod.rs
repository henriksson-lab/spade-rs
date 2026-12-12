pub mod convert_bin_to_fasta;
pub mod gbuilder;
pub mod gfa_split;
pub mod gmapper;
pub mod gsimplifier;
pub mod kmer_estimating;
pub mod kmercount;
pub mod position_storage;
pub mod read_filter;
pub mod simplification;

use std::ffi::OsString;
use std::io;
use std::ops::RangeBounds;
use std::process::ExitCode;
use std::str::FromStr;

pub(crate) fn invalid_option(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

pub(crate) fn option_value(
    args: &mut impl Iterator<Item = OsString>,
    name: &str,
) -> io::Result<OsString> {
    args.next()
        .filter(|value| !value.is_empty())
        .ok_or_else(|| invalid_option(format!("missing value for {name}")))
}

pub(crate) fn option_number<T: FromStr + PartialOrd>(
    args: &mut impl Iterator<Item = OsString>,
    name: &str,
    range: impl RangeBounds<T>,
) -> io::Result<T> {
    let value = option_value(args, name)?;
    value
        .to_str()
        .and_then(|value| value.parse::<T>().ok())
        .filter(|value| range.contains(value))
        .ok_or_else(|| {
            invalid_option(format!(
                "invalid value for {name}: {}",
                value.to_string_lossy()
            ))
        })
}

#[doc(hidden)]
pub fn run_cli<T>(
    usage: &str,
    parse: impl FnOnce(std::iter::Skip<std::env::ArgsOs>) -> io::Result<Option<T>>,
    run: impl FnOnce(T) -> io::Result<()>,
) -> ExitCode {
    run_cli_from(std::env::args_os().skip(1), usage, parse, run)
}

#[doc(hidden)]
pub fn run_cli_from<T, I: Iterator<Item = OsString>>(
    argv: I,
    usage: &str,
    parse: impl FnOnce(I) -> io::Result<Option<T>>,
    run: impl FnOnce(T) -> io::Result<()>,
) -> ExitCode {
    let args = match parse(argv) {
        Ok(Some(args)) => args,
        Ok(None) => {
            println!("{usage}");
            return ExitCode::SUCCESS;
        }
        Err(error) => {
            eprintln!("{error}\n{usage}");
            return ExitCode::from(67);
        }
    };
    match run(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::from(libc::EINTR as u8)
        }
    }
}
