// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::path::Path;

use super::file_read_flags::FileReadFlags;
use super::parser::{Parser, select_parser};
use super::read_stream::ReadStreamSource;
use super::single_read::SingleRead;

pub struct FileReadStream {
    parser: Parser,
}

impl FileReadStream {
    pub fn new(filename: &Path, flags: FileReadFlags) -> io::Result<Self> {
        if !filename.try_exists()? {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("File {} doesn't exist or can't be read", filename.display()),
            ));
        }
        Ok(Self {
            parser: select_parser(filename, flags)?,
        })
    }
}

impl ReadStreamSource<SingleRead> for FileReadStream {
    fn is_open(&self) -> bool {
        self.parser.is_open()
    }

    fn eof(&mut self) -> bool {
        self.parser.eof()
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        self.parser.read(value)?;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.parser.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.parser.reset()
    }
}
