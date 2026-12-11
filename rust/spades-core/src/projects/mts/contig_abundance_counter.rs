// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
    single_read::SingleRead,
};
use crate::common::sequence::rtseq::RtSeq;

use super::contig_abundance::{AbVar, Abundance, ProfileCounter, make_trivial};
use super::{invalid_option, option_number, option_path};

pub const USAGE: &str = "Usage: contig_abundance_counter -k KMER -c CONTIGS -n SAMPLES -m KMER_PROFILE_PREFIX -o OUTPUT [-v] [-l MIN_LENGTH]";

pub struct Args {
    pub k: u32,
    pub contigs_path: PathBuf,
    pub sample_count: usize,
    pub kmer_profile_prefix: PathBuf,
    pub output: PathBuf,
    pub variance: bool,
    pub min_length: usize,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut k = None;
    let mut contigs_path = None;
    let mut sample_count = None;
    let mut kmer_profile_prefix = None;
    let mut output = None;
    let mut variance = false;
    let mut min_length = 0;
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = Some(option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE as u32)?),
            Some("-c") => contigs_path = Some(option_path(&mut args, "-c")?),
            Some("-n") => sample_count = Some(option_number(&mut args, "-n", 1..)?),
            Some("-m") => kmer_profile_prefix = Some(option_path(&mut args, "-m")?),
            Some("-o") => output = Some(option_path(&mut args, "-o")?),
            Some("-v") => variance = true,
            Some("-l") => min_length = option_number(&mut args, "-l", ..)?,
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
        k: k.ok_or_else(|| invalid_option("-k is required"))?,
        contigs_path: contigs_path.ok_or_else(|| invalid_option("-c is required"))?,
        sample_count: sample_count.ok_or_else(|| invalid_option("-n is required"))?,
        kmer_profile_prefix: kmer_profile_prefix.ok_or_else(|| invalid_option("-m is required"))?,
        output: output.ok_or_else(|| invalid_option("-o is required"))?,
        variance,
        min_length,
    }))
}

struct Runner;

impl Runner {
    fn run<T, W: Write>(
        counter: &ProfileCounter<T>,
        min_length: usize,
        contigs: &mut FileReadStream,
        output: &mut W,
        write_cell: impl Fn(&mut W, T) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut contig = SingleRead::default();
        while !contigs.eof() {
            contigs.read(&mut contig)?;
            if contig.size() < min_length {
                break;
            }
            if let Some(profile) = counter.profile(contig.get_sequence_string())? {
                output.write_all(contig.name())?;
                output.write_all(b"\t")?;
                for value in profile {
                    write_cell(output, value)?;
                }
                output.write_all(b"\n")?;
            }
        }
        Ok(())
    }
}

pub fn run(args: Args) -> io::Result<()> {
    let mut contigs = FileReadStream::new(&args.contigs_path, FileReadFlags::default())?;
    let mut output = BufWriter::new(File::create(args.output)?);
    if args.variance {
        let counter = make_trivial::<AbVar>(args.k, &args.kmer_profile_prefix, args.sample_count)?;
        Runner::run(
            &counter,
            args.min_length,
            &mut contigs,
            &mut output,
            |out, value| write!(out, "{:.2}\t{:.2}\t", value.ab, value.var),
        )?;
    } else {
        let counter =
            make_trivial::<Abundance>(args.k, &args.kmer_profile_prefix, args.sample_count)?;
        Runner::run(
            &counter,
            args.min_length,
            &mut contigs,
            &mut output,
            |out, value| write!(out, "{value:.2}\t"),
        )?;
    }
    contigs.close()?;
    output.flush()
}
