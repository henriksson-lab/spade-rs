// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};

use tempfile::NamedTempFile;

fn cutoff_and_type(filename: &str) -> Option<(&str, &str)> {
    let mut fields = filename.rsplit('.');
    if fields.next()? != "fasta" {
        return None;
    }
    let kind = fields.next()?;
    if !matches!(kind, "circular" | "linears" | "linearrepeat") {
        return None;
    }
    let (_, cutoff) = fields.next()?.rsplit_once('_')?;
    (cutoff.chars().count() <= 4).then_some((cutoff, kind))
}

pub fn main(output_dir: &Path) -> io::Result<()> {
    let contigs = output_dir.join("final_contigs.fasta");
    let scaffolds = output_dir.join("scaffolds.fasta");
    let mut temporary = NamedTempFile::new_in(output_dir)?;
    {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        for entry in fs::read_dir(output_dir)? {
            let entry = entry?;
            let name = entry.file_name();
            let Some(name) = name.to_str() else { continue };
            let Some((cutoff, kind)) = cutoff_and_type(name) else {
                continue;
            };
            for line in BufReader::new(File::open(entry.path())?).lines() {
                let line = line?;
                let line = line.trim();
                if line.starts_with('>') {
                    writeln!(writer, "{line}_cutoff_{cutoff}_type_{kind}")?;
                } else {
                    writeln!(writer, "{line}")?;
                }
            }
        }
        writer.flush()?;
    }
    if temporary.as_file().metadata()?.len() == 0 {
        match fs::remove_file(contigs) {
            Ok(()) => {}
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }
    } else {
        temporary.persist(&contigs)?;
        super::copy_files::main([(contigs.as_path(), scaffolds.as_path())])?;
    }
    Ok(())
}
