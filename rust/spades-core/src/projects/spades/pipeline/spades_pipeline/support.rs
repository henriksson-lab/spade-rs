// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};

use flate2::bufread::MultiGzDecoder;

use crate::common::io::reads::osequencestream::{DEFAULT_WRAP_WIDTH, FastaWriter};

pub type FastaRecord = (String, String);

pub(crate) fn open_input(path: &Path, gzipped: bool) -> io::Result<Box<dyn BufRead>> {
    let file = BufReader::new(File::open(path)?);
    if gzipped {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(file))
    }
}

pub(crate) fn process_readline(input: &mut dyn BufRead, line: &mut String) -> io::Result<bool> {
    line.clear();
    let read = input.read_line(line)?;
    line.truncate(line.trim_end().len());
    Ok(read != 0)
}

pub fn read_fasta(path: &Path, gzipped: bool) -> io::Result<Vec<FastaRecord>> {
    let mut file = open_input(path, gzipped)?;
    let mut records = Vec::new();
    let mut name = None;
    let mut sequence = String::new();
    let mut line = String::new();
    while process_readline(&mut *file, &mut line)? {
        if line.starts_with('>') {
            if let Some(previous) = name.replace(line.clone()) {
                records.push((previous, std::mem::take(&mut sequence)));
            }
        } else if name.is_some() {
            sequence.push_str(line.trim());
        }
    }
    if let Some(name) = name {
        records.push((name, sequence));
    }
    Ok(records)
}

pub fn write_fasta(path: &Path, fasta: &[FastaRecord]) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for (name, sequence) in fasta {
        if let Some(name) = name.strip_prefix('>')
            && sequence.is_ascii()
        {
            FastaWriter::write_named(&mut output, name.as_bytes(), sequence.as_bytes())?;
        } else {
            writeln!(output, "{name}")?;
            let mut start = 0;
            for (end, _) in sequence.char_indices().step_by(DEFAULT_WRAP_WIDTH).skip(1) {
                writeln!(output, "{}", &sequence[start..end])?;
                start = end;
            }
            if start < sequence.len() {
                writeln!(output, "{}", &sequence[start..])?;
            }
        }
    }
    output.flush()
}

pub fn break_scaffolds(
    input: &Path,
    threshold: usize,
    replace_char: char,
    gzipped: bool,
) -> io::Result<(bool, Vec<FastaRecord>)> {
    let mut output = Vec::new();
    let mut modified = false;
    for (name, sequence) in read_fasta(input, gzipped)? {
        let mut words = name.split_whitespace();
        let identifier = words.next().unwrap_or(&name);
        let comment = words.collect::<Vec<_>>().join(" ");
        let mut number = 1;
        let mut contig_start = 0;
        let mut remaining = 0;
        let mut add_contig = |contig: &str| {
            let name = format!("{identifier}_{number} {comment}");
            let sequence = if replace_char == 'N' {
                contig.to_owned()
            } else {
                contig.replace('N', &replace_char.to_string())
            };
            output.push((name, sequence));
            number += 1;
        };
        while let Some(offset) = sequence[remaining..].find('N') {
            let start = remaining + offset;
            let length = sequence.as_bytes()[start..]
                .iter()
                .take_while(|&&base| base == b'N')
                .count();
            let end = start + length;
            remaining = end;
            modified |= replace_char != 'N';
            if length >= threshold {
                modified = true;
                if contig_start < start {
                    add_contig(&sequence[contig_start..start]);
                }
                contig_start = end;
            }
        }
        if contig_start < sequence.len() {
            add_contig(&sequence[contig_start..]);
        }
    }
    Ok((modified, output))
}
