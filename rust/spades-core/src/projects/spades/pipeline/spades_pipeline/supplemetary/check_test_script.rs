// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    io::{self, Write},
    path::Path,
};

use super::super::support::read_fasta;

pub enum TestMode<'a> {
    Rna {
        transcripts: &'a Path,
    },
    Assembly {
        contigs: &'a Path,
        scaffolds: &'a Path,
        plasmid: bool,
    },
}

fn test_failed(reason: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("TEST FAILED: {reason}"))
}

pub fn main(mode: TestMode<'_>, log: &mut dyn Write) -> io::Result<()> {
    match mode {
        TestMode::Rna { transcripts } => {
            if !transcripts.is_file() {
                return Err(test_failed(format!(
                    "{} does not exist!",
                    transcripts.display()
                )));
            }
        }
        TestMode::Assembly {
            contigs,
            scaffolds,
            plasmid,
        } => {
            let expected = if plasmid { 9689 } else { 1000 };
            for file in [contigs, scaffolds] {
                if !file.is_file() {
                    return Err(test_failed(format!("{} does not exist!", file.display())));
                }
                let sequences = read_fasta(file, false)?;
                let [(_, sequence)] = sequences.as_slice() else {
                    let reason = if sequences.is_empty() {
                        format!("{} does not contain contigs!", file.display())
                    } else {
                        format!(
                            "{} contains more than 1 contig ({})!",
                            file.display(),
                            sequences.len()
                        )
                    };
                    return Err(test_failed(reason));
                };
                let length = sequence.chars().count();
                if length != expected {
                    let relation = if length > expected { "more" } else { "less" };
                    return Err(test_failed(format!(
                        "{} contains {relation} than {expected} bp ({length} bp)!",
                        file.display()
                    )));
                }
            }
        }
    }
    writeln!(log, "\n========= TEST PASSED CORRECTLY.")
}
