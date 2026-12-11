// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io;
use std::path::Path;

/// Opens an input stream and includes the path in any opening error.
pub fn open_file(path: impl AsRef<Path>) -> io::Result<File> {
    let path = path.as_ref();
    File::open(path).map_err(|error| {
        io::Error::new(
            error.kind(),
            format!("Cannot open file '{}': {error}", path.display()),
        )
    })
}
