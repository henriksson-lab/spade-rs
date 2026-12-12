pub mod annotation;
pub mod contig_abundance;
pub mod contig_abundance_counter;
pub mod formats;
pub mod kmc_api;
pub mod kmer_multiplicity_counter;
pub mod prop_binning;
pub mod propagate;
pub mod read_binning;
pub mod stats;

use std::ffi::OsString;
use std::io;
use std::iter::Peekable;
use std::ops::RangeBounds;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::str::FromStr;
use std::thread;

use crate::common::io::binary::{graph_pack::BasePackIo, io_base::IoBase};
use crate::common::pipeline::{
    graph_pack::{GraphPack, GraphPackOptions},
    graph_pack_helpers::ensure_basic_mapping,
};

fn invalid_option(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

fn option_path(args: &mut impl Iterator<Item = OsString>, name: &str) -> io::Result<PathBuf> {
    args.next()
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
        .ok_or_else(|| invalid_option(format!("missing value for {name}")))
}

fn option_list(
    args: &mut Peekable<impl Iterator<Item = OsString>>,
    name: &str,
) -> io::Result<Vec<OsString>> {
    let mut values = Vec::new();
    while let Some(value) = args.next_if(|value| {
        !value.is_empty() && value.to_str().is_none_or(|value| !value.starts_with('-'))
    }) {
        values.push(value);
    }
    if values.is_empty() {
        return Err(invalid_option(format!("missing values for {name}")));
    }
    Ok(values)
}

fn option_number<T: FromStr + PartialOrd>(
    args: &mut impl Iterator<Item = OsString>,
    name: &str,
    range: impl RangeBounds<T>,
) -> io::Result<T> {
    let value = option_path(args, name)?;
    value
        .to_str()
        .and_then(|value| value.parse::<T>().ok())
        .filter(|value| range.contains(value))
        .ok_or_else(|| invalid_option(format!("invalid value for {name}: {}", value.display())))
}

fn load_mapping_graph_pack(k: u32, basename: &Path, library_count: usize) -> io::Result<GraphPack> {
    let mut pack = GraphPack::new(
        k,
        &std::env::temp_dir(),
        &[] as &[&[u8]],
        GraphPackOptions {
            library_count,
            flanking_range: 50,
            max_mapping_gap: 0,
            max_gap_diff: 0,
            nthreads: thread::available_parallelism().map_or(1, usize::from),
        },
        true,
    );
    BasePackIo::default().load(basename, &mut pack)?;
    pack.set_attached(pack.kmer_mapper_handler(), true);
    ensure_basic_mapping(&mut pack, true)?;
    Ok(pack)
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
            return ExitCode::FAILURE;
        }
    };
    match run(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
