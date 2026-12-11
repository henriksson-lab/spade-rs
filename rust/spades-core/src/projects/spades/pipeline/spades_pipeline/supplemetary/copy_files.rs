// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{fs, io, path::Path};

#[cfg(unix)]
fn same_file(input: &Path, output: &Path) -> io::Result<bool> {
    use std::os::unix::fs::MetadataExt;

    let input = fs::metadata(input)?;
    match fs::metadata(output) {
        Ok(output) => Ok(input.dev() == output.dev() && input.ino() == output.ino()),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(false),
        Err(error) => Err(error),
    }
}

#[cfg(not(unix))]
fn same_file(input: &Path, output: &Path) -> io::Result<bool> {
    Ok(output.exists() && fs::canonicalize(input)? == fs::canonicalize(output)?)
}

pub fn main<'a>(files: impl IntoIterator<Item = (&'a Path, &'a Path)>) -> io::Result<()> {
    for (input, output) in files {
        if input.is_file() {
            if same_file(input, output)? {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "{} and {} are the same file",
                        input.display(),
                        output.display()
                    ),
                ));
            }
            let mut source = fs::File::open(input)?;
            let mut destination = fs::File::create(output)?;
            io::copy(&mut source, &mut destination)?;
        }
    }
    Ok(())
}
