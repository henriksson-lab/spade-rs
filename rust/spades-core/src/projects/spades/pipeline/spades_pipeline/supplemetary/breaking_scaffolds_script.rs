// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{fs, io, path::Path};

use super::super::support::{break_scaffolds, write_fasta};

pub fn main(scaffolds: &Path, misc_dir: &Path, threshold: usize) -> io::Result<()> {
    if scaffolds.is_file() {
        fs::create_dir_all(misc_dir)?;
        let (modified, fasta) = break_scaffolds(scaffolds, threshold, 'N', false)?;
        if modified {
            write_fasta(&misc_dir.join("broken_scaffolds.fasta"), &fasta)?;
        }
    }
    Ok(())
}
