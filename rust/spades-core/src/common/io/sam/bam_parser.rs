// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::fs::File;
use std::io::{self, Read};
use std::path::PathBuf;

use noodles_bam as bam;

use crate::common::io::reads::file_read_flags::{FileReadFlags, OffsetType};
use crate::common::io::reads::read_stream::ReadStreamSource;
use crate::common::io::reads::single_read::SingleRead;

type BamReader = bam::io::Reader<Box<dyn Read + Send>>;

pub struct BamParser {
    filename: PathBuf,
    flags: FileReadFlags,
    reader: Option<BamReader>,
    seq: bam::Record,
    eof: bool,
}

impl BamParser {
    pub fn new(filename: impl Into<PathBuf>, flags: FileReadFlags) -> io::Result<Self> {
        let mut parser = Self {
            filename: filename.into(),
            flags,
            reader: None,
            seq: bam::Record::default(),
            eof: true,
        };
        parser.open()?;
        Ok(parser)
    }

    fn open(&mut self) -> io::Result<()> {
        let bgzf = bam::io::Reader::new(File::open(&self.filename)?).into_inner();
        let mut reader = BamReader::from(Box::new(bgzf) as Box<dyn Read + Send>);
        let mut header = reader.header_reader();
        if header.read_magic_number()? != *b"BAM\x01" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM magic number",
            ));
        }
        header.raw_sam_header_reader()?.discard_to_end()?;
        header.read_reference_sequences()?;

        self.reader = Some(reader);
        self.read_ahead()
    }

    fn read_ahead(&mut self) -> io::Result<()> {
        let reader = self.reader.as_mut().expect("an open BAM reader");
        let result = reader.read_record(&mut self.seq);
        self.eof = !matches!(&result, Ok(count) if *count > 0);
        result.map(|_| ())
    }
}

impl ReadStreamSource<SingleRead> for BamParser {
    fn is_open(&self) -> bool {
        self.reader.is_some()
    }

    fn eof(&mut self) -> bool {
        self.eof
    }

    fn read(&mut self, value: &mut SingleRead) -> io::Result<()> {
        if !self.is_open() || self.eof {
            return Ok(());
        }

        // BamTools exposes QueryBases and Qualities in their BAM-stored orientation.
        let sequence: Vec<u8> = self.seq.sequence().iter().collect();
        let flags = self.flags;
        *value = if flags.use_name {
            let name = match self.seq.name() {
                Some(name) => {
                    let name: &[u8] = name.as_ref();
                    name.to_vec()
                }
                None => b"*".to_vec(),
            };
            if flags.use_quality {
                let scores = self.seq.quality_scores();
                // Noodles presents an all-missing quality buffer as empty. BamTools
                // preserved its 0xff bytes and applied the offset only in SingleRead.
                let quality = match scores.as_ref().first() {
                    None | Some(0xff) => vec![0xff; sequence.len()],
                    _ => scores
                        .iter()
                        .map(|score| score.wrapping_add(OffsetType::PhredOffset as u8))
                        .collect(),
                };
                SingleRead::with_quality_offset(
                    name,
                    Vec::new(),
                    sequence,
                    quality,
                    flags.offset,
                    (0, 0),
                    flags.validate,
                )?
            } else {
                SingleRead::with_name(name, sequence, (0, 0), flags.validate)?
            }
        } else {
            SingleRead::new(sequence, (0, 0), flags.validate)?
        };

        self.read_ahead()
    }

    fn close(&mut self) -> io::Result<()> {
        self.reader = None;
        self.eof = true;
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        self.close()?;
        self.open()
    }
}
