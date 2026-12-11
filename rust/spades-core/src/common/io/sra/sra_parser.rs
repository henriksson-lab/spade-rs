// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    io,
    path::{Path, PathBuf},
};

use crate::common::io::reads::{
    file_read_flags::FileReadFlags, read_stream::ReadStreamSource, single_read::SingleRead,
};

use super::ngs::Reads;

pub struct SraParser {
    path: PathBuf,
    flags: FileReadFlags,
    source: Option<Reads>,
    eof: bool,
}

impl SraParser {
    pub fn new(path: &Path, flags: FileReadFlags) -> io::Result<Self> {
        let mut parser = Self {
            path: path.to_path_buf(),
            flags,
            source: None,
            eof: true,
        };
        parser.open()?;
        Ok(parser)
    }

    fn open(&mut self) -> io::Result<()> {
        // Pass a local path to VDB and avoid treating missing inputs as accessions.
        self.path.metadata()?;
        let source = Reads::open(&self.path)?;
        self.source = Some(source);
        self.next(true)
    }

    fn next(&mut self, first: bool) -> io::Result<()> {
        self.eof = true;
        if let Some(source) = &mut self.source {
            if !first && source.next_fragment()? {
                self.eof = false;
                return Ok(());
            }
            while source.next_read()? {
                if (!self.flags.paired || source.num_fragments()? == 2) && source.next_fragment()? {
                    self.eof = false;
                    break;
                }
            }
        }
        Ok(())
    }
}

impl ReadStreamSource<SingleRead> for SraParser {
    fn is_open(&self) -> bool {
        self.source.is_some()
    }

    fn eof(&mut self) -> bool {
        self.eof
    }

    fn read(&mut self, read: &mut SingleRead) -> io::Result<()> {
        let Some(source) = self.source.as_ref().filter(|_| !self.eof) else {
            return Ok(());
        };
        let bases = source.bases()?;
        let flags = self.flags;
        *read = if flags.use_name && flags.use_quality {
            SingleRead::with_quality_offset(
                source.name()?,
                Vec::new(),
                bases,
                source.qualities()?,
                flags.offset,
                (0, 0),
                flags.validate,
            )?
        } else if flags.use_name {
            SingleRead::with_name(source.name()?, bases, (0, 0), flags.validate)?
        } else {
            SingleRead::new(bases, (0, 0), flags.validate)?
        };
        self.next(false)
    }

    fn close(&mut self) -> io::Result<()> {
        self.source = None;
        self.eof = true;
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        self.close()?;
        self.open()
    }
}
