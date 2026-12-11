// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs,
    io::{self, Write},
    path::Path,
};

use super::super::support::{break_scaffolds, write_fasta};

pub fn main(args_file: &Path, dst: &Path, threshold: usize, log: &mut dyn Write) -> io::Result<()> {
    let contents = fs::read_to_string(args_file)?;
    let arguments: Vec<_> = contents.lines().map(str::trim_end).collect();
    for group in arguments.chunks_exact(3) {
        let [gzipped, input, output] = group else {
            unreachable!("argument group has three lines")
        };
        let (_, fasta) = break_scaffolds(Path::new(input), threshold, 'A', *gzipped == "True")?;
        writeln!(
            log,
            "== Processing additional contigs ({input}): changing Ns to As and splitting by continues (>= {threshold}) Ns fragments (results are in {} directory)",
            dst.display()
        )?;
        write_fasta(Path::new(output), &fasta)?;
    }
    Ok(())
}
