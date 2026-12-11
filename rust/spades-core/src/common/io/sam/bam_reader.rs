// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::File,
    io::{self, Read, Write},
    mem,
    path::PathBuf,
};

use noodles_bam as bam;
use noodles_sam::{Header, alignment::RecordBuf};

use crate::common::io::reads::{
    osequencestream::{FastaWriter, RecordWriter},
    read_stream::{ReadSize, ReadStreamSource},
    single_read::SingleRead,
};
use crate::common::sequence::nucl::{dignucl, is_nucl};

#[derive(Clone, Debug, Default)]
pub struct BamRead {
    alignment: RecordBuf,
}

impl BamRead {
    pub fn from_record(alignment: RecordBuf) -> Self {
        Self { alignment }
    }

    pub fn record(&self) -> &RecordBuf {
        &self.alignment
    }

    pub fn into_record(self) -> RecordBuf {
        self.alignment
    }

    pub fn name(&self) -> &[u8] {
        self.alignment.name().map_or(&[], AsRef::as_ref)
    }

    pub fn get_sequence_string(&self) -> &[u8] {
        self.alignment.sequence().as_ref()
    }

    pub fn get_phred_quality_string(&self) -> Vec<u8> {
        let scores = self.alignment.quality_scores().as_ref();
        if scores.is_empty() {
            vec![0xff; self.get_sequence_string().len()]
        } else {
            scores.iter().map(|score| score.wrapping_add(33)).collect()
        }
    }

    pub fn to_single_read(&self) -> SingleRead {
        SingleRead::with_name(
            self.name().to_vec(),
            self.get_sequence_string().to_vec(),
            (0, 0),
            true,
        )
        .expect("BAM bases without quality scores")
    }

    pub fn base_at(&self, index: usize) -> u8 {
        let base = self.get_sequence_string()[index];
        debug_assert!(is_nucl(base));
        dignucl(base)
    }
}

impl ReadSize for BamRead {
    fn size(&self) -> usize {
        self.get_sequence_string().len()
    }

    fn nucl_count(&self) -> u64 {
        self.size() as u64
    }
}

impl RecordWriter<BamRead> for FastaWriter {
    fn write<W: Write + ?Sized>(stream: &mut W, read: &BamRead) -> io::Result<()> {
        Self::write_named(stream, read.name(), read.get_sequence_string())
    }
}

type BamReader = bam::io::Reader<Box<dyn Read + Send>>;

/// A BAM stream that preserves flags, read-group metadata, and auxiliary tags.
pub struct UnmappedBamStream {
    filename: PathBuf,
    reader: Option<BamReader>,
    header: Header,
    next: BamRead,
    eof: bool,
}

impl UnmappedBamStream {
    pub fn new(filename: impl Into<PathBuf>) -> io::Result<Self> {
        let mut stream = Self {
            filename: filename.into(),
            reader: None,
            header: Header::default(),
            next: BamRead::default(),
            eof: true,
        };
        stream.open()?;
        Ok(stream)
    }

    pub fn header(&self) -> &Header {
        &self.header
    }

    fn open(&mut self) -> io::Result<()> {
        let bgzf = bam::io::Reader::new(File::open(&self.filename)?).into_inner();
        let mut reader = BamReader::from(Box::new(bgzf) as Box<dyn Read + Send>);
        self.header = reader.read_header()?;
        self.reader = Some(reader);
        self.read_ahead()
    }

    fn read_ahead(&mut self) -> io::Result<()> {
        let result = self
            .reader
            .as_mut()
            .expect("an open BAM reader")
            .read_record_buf(&self.header, &mut self.next.alignment);
        self.eof = !matches!(&result, Ok(count) if *count > 0);
        result.map(|_| ())
    }
}

impl ReadStreamSource<BamRead> for UnmappedBamStream {
    fn is_open(&self) -> bool {
        self.reader.is_some()
    }

    fn eof(&mut self) -> bool {
        self.eof
    }

    fn read(&mut self, value: &mut BamRead) -> io::Result<()> {
        if self.is_open() && !self.eof {
            mem::swap(value, &mut self.next);
            self.read_ahead()?;
        }
        Ok(())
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
