// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use crate::common::io::reads::{
    fasta_fastq_gz_parser::FastaFastqGzParser, file_read_flags::FileReadFlags,
    read_stream::ReadStreamSource, single_read::SingleRead,
};

pub type FastaRecord = (Vec<u8>, Vec<u8>);

pub fn rev_comp(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|&base| match base {
            b'A' => b'T',
            b'T' => b'A',
            b'G' => b'C',
            b'C' => b'G',
            b'N' => b'N',
            _ => {
                path_log!("Unrecognized symbol: {}", char::from(base));
                b'N'
            }
        })
        .collect()
}

pub fn read_fasta_edges(filename: &Path, add_rc: bool) -> io::Result<Vec<Vec<u8>>> {
    let mut source = FastaFastqGzParser::new(filename, FileReadFlags::only_names())?;
    let mut edges = Vec::new();
    let mut record = SingleRead::default();
    while !source.eof() {
        source.read(&mut record)?;
        let mut sequence = record.get_sequence_string().to_vec();
        for base in &mut sequence {
            if *base == b'U' {
                *base = b'T';
            }
        }
        let reverse = add_rc.then(|| rev_comp(&sequence));
        edges.push(sequence);
        edges.extend(reverse);
    }
    Ok(edges)
}

pub fn read_fasta(filename: &Path) -> io::Result<Vec<FastaRecord>> {
    let mut source = FastaFastqGzParser::new(filename, FileReadFlags::only_names())?;
    let mut records = Vec::new();
    let mut record = SingleRead::default();
    while !source.eof() {
        source.read(&mut record)?;
        records.push((
            record.name().trim_ascii().to_vec(),
            record.get_sequence_string().trim_ascii().to_vec(),
        ));
    }
    Ok(records)
}
