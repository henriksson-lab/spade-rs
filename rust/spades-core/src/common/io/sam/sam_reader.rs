// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

use noodles_sam as sam;

use super::read::{PairedSamRead, SingleSamRead};
use crate::common::io::open_gzip_transparent;

type SamReader = sam::io::Reader<Box<dyn BufRead + Send>>;

pub struct MappedSamStream {
    filename: PathBuf,
    reader: Option<SamReader>,
    header: sam::Header,
    next_record: Option<SingleSamRead>,
}

impl MappedSamStream {
    pub fn new(filename: impl AsRef<Path>) -> io::Result<Self> {
        let mut stream = Self {
            filename: filename.as_ref().to_owned(),
            reader: None,
            header: sam::Header::default(),
            next_record: None,
        };
        stream.open()?;
        Ok(stream)
    }

    fn open(&mut self) -> io::Result<()> {
        let input = open_gzip_transparent(&self.filename, 64 * 1024)?;
        let mut reader = SamReader::new(input);
        self.header = reader.read_header()?;
        self.next_record = Self::read_ahead(&mut reader, &self.header)?;
        self.reader = Some(reader);
        Ok(())
    }

    fn read_ahead(
        reader: &mut SamReader,
        header: &sam::Header,
    ) -> io::Result<Option<SingleSamRead>> {
        let mut record = sam::Record::default();
        if reader.read_record(&mut record)? == 0 {
            return Ok(None);
        }
        SingleSamRead::from_sam_record(&record, header).map(Some)
    }

    pub fn is_open(&self) -> bool {
        self.reader.is_some()
    }

    pub fn eof(&self) -> bool {
        self.next_record.is_none()
    }

    pub fn read(&mut self) -> io::Result<Option<SingleSamRead>> {
        if let Some(record) = self.next_record.take() {
            let reader = self
                .reader
                .as_mut()
                .expect("a buffered record belongs to an open SAM stream");
            self.next_record = Self::read_ahead(reader, &self.header)?;
            Ok(Some(record))
        } else {
            Ok(None)
        }
    }

    pub fn read_pair(&mut self) -> io::Result<Option<PairedSamRead>> {
        let Some(left) = self.read()? else {
            return Ok(None);
        };
        let right = self.read()?.unwrap_or_default();
        Ok(Some(PairedSamRead::new(left, right)))
    }

    pub fn get_contig_name(&self, index: i32) -> Option<&[u8]> {
        let (name, _) = self
            .header
            .reference_sequences()
            .get_index(usize::try_from(index).ok()?)?;
        Some(name.as_ref())
    }

    pub fn close(&mut self) {
        self.reader = None;
        self.next_record = None;
        self.header = sam::Header::default();
    }

    pub fn reset(&mut self) -> io::Result<()> {
        self.close();
        self.open()
    }
}
