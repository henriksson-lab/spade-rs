// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, BufRead};
use std::path::PathBuf;

use crate::common::io::open_gzip_transparent;

use super::file_read_flags::FileReadFlags;
use super::kseq::{BUFFER_SIZE, Kseq, KseqRead};
use super::read_stream::ReadStreamSource;
use super::single_read::SingleRead;

pub struct FastaFastqGzParser {
    filename: PathBuf,
    flags: FileReadFlags,
    source: Option<Kseq<Box<dyn BufRead + Send>>>,
    eof: bool,
}

impl FastaFastqGzParser {
    pub fn new(filename: impl Into<PathBuf>, flags: FileReadFlags) -> io::Result<Self> {
        let mut parser = Self {
            filename: filename.into(),
            flags,
            source: None,
            eof: true,
        };
        parser.open()?;
        Ok(parser)
    }

    fn open(&mut self) -> io::Result<()> {
        self.source = Some(Kseq::new(open_gzip_transparent(
            &self.filename,
            BUFFER_SIZE,
        )?));
        self.eof = false;
        self.read_ahead()
    }

    fn read_ahead(&mut self) -> io::Result<()> {
        let source = self.source.as_mut().expect("an open FASTA/FASTQ source");
        let result = source.read();
        self.eof = !matches!(&result, Ok(KseqRead::Record));
        result.map(|_| ())
    }
}

impl ReadStreamSource<SingleRead> for FastaFastqGzParser {
    fn is_open(&self) -> bool {
        self.source.is_some()
    }

    fn eof(&mut self) -> bool {
        self.eof
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        let Some(source) = &self.source else {
            return Ok(());
        };
        if self.eof {
            return Ok(());
        }

        let record = source.record();
        let sequence = c_string_bytes(&record.sequence);
        let flags = self.flags;
        *value = if flags.use_name {
            let name = c_string_bytes(&record.name);
            let comment = record
                .comment
                .as_deref()
                .map(c_string_bytes)
                .unwrap_or_default();
            match record.quality.as_deref() {
                Some(quality) if flags.use_quality => SingleRead::with_quality_offset(
                    name,
                    comment,
                    sequence,
                    c_string_bytes(quality),
                    flags.offset,
                    (0, 0),
                    flags.validate,
                )?,
                _ => SingleRead::with_comment(name, comment, sequence, (0, 0), flags.validate)?,
            }
        } else if let Some(comment) = record.comment.as_deref().filter(|_| flags.use_comment) {
            SingleRead::with_comment(
                Vec::new(),
                c_string_bytes(comment),
                sequence,
                (0, 0),
                flags.validate,
            )?
        } else {
            SingleRead::new(sequence, (0, 0), flags.validate)?
        };

        self.read_ahead()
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

fn c_string_bytes(bytes: &[u8]) -> Vec<u8> {
    let length = bytes
        .iter()
        .position(|byte| *byte == 0)
        .unwrap_or(bytes.len());
    bytes[..length].to_vec()
}
