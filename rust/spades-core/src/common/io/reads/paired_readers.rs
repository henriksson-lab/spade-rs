// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::path::{Path, PathBuf};

use super::file_read_flags::FileReadFlags;
use super::file_reader::FileReadStream;
use super::paired_read::{PairedRead, TellSeqRead};
use super::read_stream::ReadStreamSource;

pub struct SeparatePairedReadStream {
    insert_size: usize,
    first: FileReadStream,
    second: FileReadStream,
    filename1: PathBuf,
    filename2: PathBuf,
}

impl SeparatePairedReadStream {
    pub fn new(
        filename1: &Path,
        filename2: &Path,
        insert_size: usize,
        flags: FileReadFlags,
    ) -> io::Result<Self> {
        Ok(Self {
            insert_size,
            first: FileReadStream::new(filename1, flags)?,
            second: FileReadStream::new(filename2, flags)?,
            filename1: filename1.to_path_buf(),
            filename2: filename2.to_path_buf(),
        })
    }
}

impl ReadStreamSource<PairedRead> for SeparatePairedReadStream {
    fn is_open(&self) -> bool {
        self.first.is_open() && self.second.is_open()
    }

    fn eof(&mut self) -> bool {
        // A length mismatch must remain observable from the fallible read().
        self.first.eof() && self.second.eof()
    }

    fn read(&mut self, value: &mut PairedRead) -> io::Result<()> {
        let first_eof = self.first.eof();
        let second_eof = self.second.eof();
        if first_eof != second_eof {
            return Err(unequal_read_pairs(&[&self.filename1, &self.filename2]));
        }
        if first_eof {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "paired read stream exhausted",
            ));
        }

        value.set_orig_insert_size(self.insert_size);
        self.first.read(value.first_mut())?;
        self.second.read(value.second_mut())
    }

    fn close(&mut self) -> io::Result<()> {
        self.first.close()?;
        self.second.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.first.reset()?;
        self.second.reset()
    }
}

pub struct InterleavingPairedReadStream {
    filename: PathBuf,
    insert_size: usize,
    single: FileReadStream,
}

impl InterleavingPairedReadStream {
    pub fn new(filename: &Path, insert_size: usize, mut flags: FileReadFlags) -> io::Result<Self> {
        flags.paired = true;
        Ok(Self {
            filename: filename.to_path_buf(),
            insert_size,
            single: FileReadStream::new(filename, flags)?,
        })
    }
}

impl ReadStreamSource<PairedRead> for InterleavingPairedReadStream {
    fn is_open(&self) -> bool {
        self.single.is_open()
    }

    fn eof(&mut self) -> bool {
        self.single.eof()
    }

    fn read(&mut self, value: &mut PairedRead) -> io::Result<()> {
        if self.single.eof() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "interleaved read stream exhausted",
            ));
        }
        value.set_orig_insert_size(self.insert_size);
        self.single.read(value.first_mut())?;
        if self.single.eof() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Unpaired read at end of interleaved file {}",
                    self.filename.display()
                ),
            ));
        }
        self.single.read(value.second_mut())
    }

    fn close(&mut self) -> io::Result<()> {
        self.single.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.single.reset()
    }
}

pub struct TellSeqReadStream {
    insert_size: usize,
    first: FileReadStream,
    second: FileReadStream,
    index: FileReadStream,
    filename1: PathBuf,
    filename2: PathBuf,
    aux: PathBuf,
}

impl TellSeqReadStream {
    pub fn new(
        filename1: &Path,
        filename2: &Path,
        aux: &Path,
        insert_size: usize,
        flags: FileReadFlags,
    ) -> io::Result<Self> {
        Ok(Self {
            insert_size,
            first: FileReadStream::new(filename1, flags)?,
            second: FileReadStream::new(filename2, flags)?,
            index: FileReadStream::new(aux, flags)?,
            filename1: filename1.to_path_buf(),
            filename2: filename2.to_path_buf(),
            aux: aux.to_path_buf(),
        })
    }
}

impl ReadStreamSource<TellSeqRead> for TellSeqReadStream {
    fn is_open(&self) -> bool {
        self.first.is_open() && self.second.is_open() && self.index.is_open()
    }

    fn eof(&mut self) -> bool {
        self.first.eof() && self.second.eof() && self.index.eof()
    }

    fn read(&mut self, value: &mut TellSeqRead) -> io::Result<()> {
        let first_eof = self.first.eof();
        let second_eof = self.second.eof();
        let index_eof = self.index.eof();
        if first_eof != second_eof {
            return Err(unequal_read_pairs(&[&self.filename1, &self.filename2]));
        }
        if first_eof != index_eof {
            if first_eof {
                return Err(unequal_read_pairs(&[&self.filename1, &self.aux]));
            }
            return Err(unequal_read_pairs(&[
                &self.filename1,
                &self.filename2,
                &self.aux,
            ]));
        }
        if first_eof {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "TellSeq read stream exhausted",
            ));
        }

        value.set_orig_insert_size(self.insert_size);
        self.first.read(value.first_mut())?;
        self.second.read(value.second_mut())?;
        self.index.read(value.aux_mut())
    }

    fn close(&mut self) -> io::Result<()> {
        self.first.close()?;
        self.second.close()?;
        self.index.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.first.reset()?;
        self.second.reset()?;
        self.index.reset()
    }
}

fn unequal_read_pairs(files: &[&Path]) -> io::Error {
    let names = files
        .iter()
        .map(|path| path.display().to_string())
        .collect::<Vec<_>>()
        .join("  ");
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("Unequal number of read-pairs detected in the following files: {names}"),
    )
}
