// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::fs::File;
use std::io::{self, BufReader, Seek, SeekFrom};
use std::ops::Range;
use std::path::{Path, PathBuf};

use crate::common::io::append_suffix;
use crate::common::io::binary::NativeValue;

use super::binary_converter::BinaryWriter;
use super::paired_read::PairedReadSeq;
use super::read_stream::{ReadStreamSource, ReadStreamStat};
use super::single_read::SingleReadSeq;

const STAT_HEADER_LEN: u64 = (2 * size_of::<usize>() + size_of::<u64>()) as u64;

pub(crate) fn portion_read_range(
    read_count: usize,
    portion_count: usize,
    portion_num: usize,
) -> Range<usize> {
    let chunks = read_count.div_ceil(BinaryWriter::CHUNK);
    // Larger portions precede smaller portions in the original chunk layout.
    let small_portion_size = chunks / portion_count;
    let big_portion_count = chunks % portion_count;
    let start_chunk = portion_num * small_portion_size + portion_num.min(big_portion_count);
    let end_chunk = start_chunk + small_portion_size + usize::from(portion_num < big_portion_count);
    let start = start_chunk
        .saturating_mul(BinaryWriter::CHUNK)
        .min(read_count);
    let end = end_chunk
        .saturating_mul(BinaryWriter::CHUNK)
        .min(read_count);
    start..end
}

struct BinaryFileStream {
    stream: Option<BufReader<File>>,
    offset: u64,
    count: usize,
    current: usize,
    filename: PathBuf,
}

impl BinaryFileStream {
    fn init(&mut self) -> io::Result<()> {
        let mut stream = match self.stream.take() {
            Some(stream) => stream,
            None => BufReader::new(File::open(&self.filename)?),
        };
        stream.seek(SeekFrom::Start(self.offset))?;
        self.stream = Some(stream);
        self.current = 0;
        Ok(())
    }

    fn new(file_name_prefix: &Path, portion_count: usize, portion_num: usize) -> io::Result<Self> {
        if portion_num >= portion_count {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "binary reads portion index out of bounds",
            ));
        }

        let filename = append_suffix(file_name_prefix, ".seq");
        let mut stat = ReadStreamStat::default();
        stat.read(&mut File::open(&filename)?)?;

        let offset_name = append_suffix(file_name_prefix, ".off");
        let offset_file = File::open(offset_name)?;
        let offset_bytes = offset_file.metadata()?.len();
        let offset_width = size_of::<usize>() as u64;
        let expected_chunks = stat.read_count.div_ceil(BinaryWriter::CHUNK);
        if offset_bytes % offset_width != 0 || offset_bytes / offset_width != expected_chunks as u64
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "binary reads offset count disagrees with statistics",
            ));
        }
        let reads = portion_read_range(stat.read_count, portion_count, portion_num);
        let offset = if !reads.is_empty() {
            let mut offsets = offset_file;
            let chunk_num = reads.start / BinaryWriter::CHUNK;
            offsets.seek(SeekFrom::Start(chunk_num as u64 * offset_width))?;
            let offset = usize::read_raw(&mut offsets)? as u64;
            if offset < STAT_HEADER_LEN {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "binary reads chunk starts inside the statistics header",
                ));
            }
            offset
        } else {
            STAT_HEADER_LEN
        };

        // As in the original streams, reset opens the selected portion on demand.
        Ok(Self {
            stream: None,
            offset,
            count: reads.len(),
            current: 0,
            filename,
        })
    }

    fn read<T>(
        &mut self,
        value: &mut T,
        read_impl: impl FnOnce(&mut BufReader<File>, &mut T) -> io::Result<()>,
    ) -> io::Result<()> {
        if self.eof() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "binary reads portion exhausted",
            ));
        }
        let stream = self.stream.as_mut().ok_or_else(|| {
            io::Error::new(io::ErrorKind::NotConnected, "binary read stream is closed")
        })?;
        let result = read_impl(stream, value);
        if result.is_ok() {
            self.current += 1;
        } else {
            // A failed record can leave the file position between records.
            self.stream = None;
        }
        result
    }

    fn is_open(&self) -> bool {
        self.stream.is_some()
    }

    fn eof(&self) -> bool {
        self.current >= self.count
    }

    fn close(&mut self) {
        self.current = 0;
        self.stream = None;
    }

    fn reset(&mut self) -> io::Result<()> {
        self.init()
    }
}

pub struct BinaryFileSingleStream {
    base: BinaryFileStream,
}

impl BinaryFileSingleStream {
    fn read_impl(stream: &mut BufReader<File>, read: &mut SingleReadSeq) -> io::Result<()> {
        read.bin_read(stream)
    }

    pub fn new(
        file_name_prefix: &Path,
        portion_count: usize,
        portion_num: usize,
    ) -> io::Result<Self> {
        Ok(Self {
            base: BinaryFileStream::new(file_name_prefix, portion_count, portion_num)?,
        })
    }

    pub fn from_file_prefix(file_name_prefix: &Path) -> io::Result<Self> {
        Self::new(file_name_prefix, 1, 0)
    }
}

impl ReadStreamSource<SingleReadSeq> for BinaryFileSingleStream {
    fn read(&mut self, value: &mut SingleReadSeq) -> io::Result<()> {
        self.base.read(value, Self::read_impl)
    }

    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close();
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}

pub struct BinaryFilePairedStream {
    base: BinaryFileStream,
    insert_size: usize,
}

impl BinaryFilePairedStream {
    fn read_impl(
        stream: &mut BufReader<File>,
        read: &mut PairedReadSeq,
        insert_size: usize,
    ) -> io::Result<()> {
        read.bin_read(stream, insert_size)
    }

    pub fn new(
        file_name_prefix: &Path,
        insert_size: usize,
        portion_count: usize,
        portion_num: usize,
    ) -> io::Result<Self> {
        Ok(Self {
            base: BinaryFileStream::new(file_name_prefix, portion_count, portion_num)?,
            insert_size,
        })
    }
}

impl ReadStreamSource<PairedReadSeq> for BinaryFilePairedStream {
    fn read(&mut self, value: &mut PairedReadSeq) -> io::Result<()> {
        let insert_size = self.insert_size;
        self.base.read(value, |stream, read| {
            Self::read_impl(stream, read, insert_size)
        })
    }

    fn is_open(&self) -> bool {
        self.base.is_open()
    }

    fn eof(&mut self) -> bool {
        self.base.eof()
    }

    fn close(&mut self) -> io::Result<()> {
        self.base.close();
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        self.base.reset()
    }
}

/// Recovers two reads in forward-forward orientation from one merged read.
pub struct BinaryUnmergingPairedStream {
    stream: BinaryFileSingleStream,
    insert_size: usize,
    read_length: usize,
}

impl BinaryUnmergingPairedStream {
    fn convert(&self, read: &SingleReadSeq) -> PairedReadSeq {
        let left_offset = read.get_left_offset();
        let right_offset = read.get_right_offset();
        if usize::from(left_offset) >= self.read_length
            || usize::from(right_offset) >= self.read_length
        {
            return PairedReadSeq::default();
        }

        let left_length = read.size().min(self.read_length - usize::from(left_offset));
        let right_length = read
            .size()
            .min(self.read_length - usize::from(right_offset));
        let seq = read.sequence();
        PairedReadSeq::new(
            SingleReadSeq::new(seq.subseq(0, left_length), (left_offset, 0), u64::MAX),
            SingleReadSeq::new(
                seq.subseq_from(read.size() - right_length),
                (0, right_offset),
                u64::MAX,
            ),
            self.insert_size,
        )
    }

    pub fn new(
        file_name_prefix: &Path,
        insert_size: usize,
        read_length: usize,
        portion_count: usize,
        portion_num: usize,
    ) -> io::Result<Self> {
        Ok(Self {
            stream: BinaryFileSingleStream::new(file_name_prefix, portion_count, portion_num)?,
            insert_size,
            read_length,
        })
    }
}

impl ReadStreamSource<PairedReadSeq> for BinaryUnmergingPairedStream {
    fn is_open(&self) -> bool {
        self.stream.is_open()
    }

    fn eof(&mut self) -> bool {
        self.stream.eof()
    }

    fn close(&mut self) -> io::Result<()> {
        self.stream.close()
    }

    fn reset(&mut self) -> io::Result<()> {
        self.stream.reset()
    }

    fn read(&mut self, value: &mut PairedReadSeq) -> io::Result<()> {
        let mut single_read = SingleReadSeq::default();
        self.stream.read(&mut single_read)?;
        *value = self.convert(&single_read);
        Ok(())
    }
}
