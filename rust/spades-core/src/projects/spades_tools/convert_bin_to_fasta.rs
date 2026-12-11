// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::io;
use std::path::{Path, PathBuf};

use crate::common::io::reads::binary_streams::BinaryFileSingleStream;
use crate::common::io::reads::io_helper::BinarySingleStream;
use crate::common::io::reads::osequencestream::OSequenceStream;
use crate::common::io::reads::rc_reader_wrapper::rc_wrap;
use crate::common::io::reads::single_read::SingleReadSeq;

use super::{invalid_option, option_value};

pub const USAGE: &str =
    "Usage: spades-convert-bin-to-fasta --prefix PATH --info_file PATH [-o PATH]
Convert binary contigs to FASTA.
  --prefix PATH              Prefix of the .off and .seq files
  --info_file PATH           Path to the binary reads info file
  -o, --output_file PATH     Output file (default: contigs.fasta)
  -h, --help                 Show help";

pub struct Args {
    pub prefix_file: PathBuf,
    pub info_file: PathBuf,
    pub output_file: PathBuf,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut prefix_file = None;
    let mut info_file = None;
    let mut output_file = PathBuf::from("contigs.fasta");
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("--prefix") => prefix_file = Some(option_value(&mut args, "--prefix")?.into()),
            Some("--info_file") => {
                info_file = Some(option_value(&mut args, "--info_file")?.into());
            }
            Some("-o" | "--output_file") => {
                output_file = option_value(&mut args, "--output_file")?.into();
            }
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    Ok(Some(Args {
        prefix_file: prefix_file.ok_or_else(|| invalid_option("--prefix is required"))?,
        info_file: info_file.ok_or_else(|| invalid_option("--info_file is required"))?,
        output_file,
    }))
}

fn get_bin_stream(prefix: &Path) -> io::Result<BinarySingleStream> {
    Ok(rc_wrap(BinarySingleStream::new(
        BinaryFileSingleStream::from_file_prefix(prefix)?,
    )))
}

fn read_from_stream(
    stream: &mut BinarySingleStream,
    output: &mut OSequenceStream,
) -> io::Result<()> {
    let mut read = SingleReadSeq::default();
    while !stream.eof() {
        stream.read(&mut read)?;
        output.write_sequence(&read.sequence())?;
    }
    Ok(())
}

pub fn run(args: Args) -> io::Result<()> {
    eprintln!(
        "Binary files: {} {}",
        args.prefix_file.display(),
        args.info_file.display()
    );
    eprintln!("Output file: {}", args.output_file.display());
    let mut stream = get_bin_stream(&args.prefix_file)?;
    let mut output = OSequenceStream::new(&args.output_file)?;
    stream.reset()?;
    read_from_stream(&mut stream, &mut output)?;
    stream.close()?;
    output.close()
}
