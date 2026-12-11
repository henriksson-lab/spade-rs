// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::{self, File},
    io::{self, BufRead, BufWriter, Write},
    path::Path,
};

use super::super::support::{open_input, process_readline};

fn invalid_read(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn write_single_read(
    input: &mut dyn BufRead,
    output: &mut dyn Write,
    name: &str,
    is_fastq: bool,
) -> io::Result<Option<String>> {
    let mut sequence = String::new();
    let mut next = String::new();
    while process_readline(input, &mut next)? {
        if next.starts_with(if is_fastq { '+' } else { '>' }) {
            break;
        }
        sequence.push_str(&next);
    }

    if is_fastq {
        if !next.starts_with('+') {
            return Err(invalid_read(format!(
                "Read {name} has no FASTQ quality separator"
            )));
        }
        let sequence_length = sequence.chars().count();
        let mut quality = String::new();
        let mut quality_length = 0;
        loop {
            if !process_readline(input, &mut next)? {
                break;
            }
            quality.push_str(&next);
            quality_length += next.chars().count();
            if quality_length >= sequence_length {
                break;
            }
        }
        if quality_length != sequence_length {
            return Err(invalid_read(format!(
                "The length of sequence and quality lines should be the same! Check read {name} (SEQ length is {sequence_length}, QUAL length is {quality_length})"
            )));
        }
        process_readline(input, &mut next)?;
        if !next.is_empty() && !next.starts_with('@') {
            return Err(invalid_read(format!(
                "Expected a FASTQ read name after {name}"
            )));
        }
        writeln!(output, "{name}\n{sequence}\n+\n{quality}")?;
    } else {
        writeln!(output, "{name}\n{sequence}")?;
    }

    Ok((!next.is_empty()).then_some(next))
}

pub fn split_interlaced_reads(
    input: &Path,
    left: &Path,
    right: &Path,
    compressed: bool,
    is_fastq: bool,
) -> io::Result<()> {
    let mut input_file = open_input(input, compressed)?;
    let mut pair = [
        BufWriter::new(File::create(left)?),
        BufWriter::new(File::create(right)?),
    ];
    let mut first = String::new();
    process_readline(&mut *input_file, &mut first)?;
    let mut next = (!first.is_empty()).then_some(first);
    let mut count = 0;
    while let Some(name) = next {
        next = write_single_read(&mut *input_file, &mut pair[count % 2], &name, is_fastq)?;
        count += 1;
    }
    if count == 0 || count % 2 != 0 {
        return Err(invalid_read(format!(
            "the number of reads in file with interlaced reads ({}) should be EVEN!",
            input.display()
        )));
    }
    for file in &mut pair {
        file.flush()?;
    }
    Ok(())
}

pub fn main(args_file: &Path, dst: &Path, log: &mut dyn Write) -> io::Result<()> {
    let contents = fs::read_to_string(args_file)?;
    let arguments: Vec<_> = contents.lines().map(str::trim_end).collect();
    for group in arguments.chunks_exact(5) {
        let [input, left, right, compressed, is_fastq] = group else {
            unreachable!("argument group has five lines")
        };
        writeln!(
            log,
            "== Splitting {input} into left and right reads (in {} directory)",
            dst.display()
        )?;
        split_interlaced_reads(
            Path::new(input),
            Path::new(left),
            Path::new(right),
            *compressed == "True",
            *is_fastq == "True",
        )?;
    }
    Ok(())
}
