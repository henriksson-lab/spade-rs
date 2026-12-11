// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::fs::File;
use std::io::{self, BufWriter, Seek, Write};
use std::path::Path;

use crate::common::io::append_suffix;
use crate::common::io::binary::NativeValue;
use crate::common::library::library_fwd::LibraryOrientation;

use super::async_read_stream::read_batches;
use super::orientation::get_rc_flags;
use super::paired_read::{PairedRead, PairedReadRecord, TellSeqRead, UniversalPairedRead};
use super::read_stream::{ReadSize, ReadStream, ReadStreamStat};
use super::single_read::{SingleRead, SingleReadSeq};

pub type CountType = usize;
pub type ReadTagger<'a, T> = &'a dyn Fn(&T) -> u64;

fn trivial_tagger<T>(_read: &T) -> u64 {
    0
}

fn idempotent_tagger(read: &SingleReadSeq) -> u64 {
    read.tag()
}

fn barcode_tagger(read: &TellSeqRead) -> u64 {
    read.aux().sequence(false).data()[0]
}

trait BinaryRecordWriter<R> {
    fn write<W: Write>(&self, stream: &mut W, read: &R) -> io::Result<()>;
}

struct ReadBinaryWriter<'a, R> {
    rc: bool,
    tagger: ReadTagger<'a, R>,
}

impl<'a, R> ReadBinaryWriter<'a, R> {
    fn new(tagger: ReadTagger<'a, R>, rc: bool) -> Self {
        Self { rc, tagger }
    }
}

impl<R: PairedReadRecord> BinaryRecordWriter<R> for ReadBinaryWriter<'_, R> {
    fn write<W: Write>(&self, stream: &mut W, read: &R) -> io::Result<()> {
        read.bin_write_tagged(stream, self.rc, (self.tagger)(read))
    }
}

struct PairedReadBinaryWriter<'a, R> {
    rc1: bool,
    rc2: bool,
    tagger: ReadTagger<'a, R>,
}

impl<'a, R> PairedReadBinaryWriter<'a, R> {
    fn new(tagger: ReadTagger<'a, R>, orientation: LibraryOrientation) -> Self {
        let (rc1, rc2) = get_rc_flags(orientation);
        Self { rc1, rc2, tagger }
    }
}

impl<R: PairedReadRecord> BinaryRecordWriter<UniversalPairedRead<R>>
    for PairedReadBinaryWriter<'_, R>
{
    fn write<W: Write>(&self, stream: &mut W, read: &UniversalPairedRead<R>) -> io::Result<()> {
        read.bin_write(
            stream,
            self.rc1,
            self.rc2,
            (self.tagger)(read.first()),
            (self.tagger)(read.second()),
        )
    }
}

struct TellSeqBinaryWriter<'a> {
    rc1: bool,
    rc2: bool,
    tagger: ReadTagger<'a, TellSeqRead>,
}

impl<'a> TellSeqBinaryWriter<'a> {
    fn new(tagger: ReadTagger<'a, TellSeqRead>, orientation: LibraryOrientation) -> Self {
        let (rc1, rc2) = get_rc_flags(orientation);
        Self { rc1, rc2, tagger }
    }
}

impl BinaryRecordWriter<TellSeqRead> for TellSeqBinaryWriter<'_> {
    fn write<W: Write>(&self, stream: &mut W, read: &TellSeqRead) -> io::Result<()> {
        let tag = (self.tagger)(read);
        read.bin_write(stream, self.rc1, self.rc2, tag, tag)
    }
}

struct CountingWriter<W> {
    inner: W,
    position: usize,
}

impl<W> CountingWriter<W> {
    fn advance(&mut self, count: usize) -> io::Result<()> {
        self.position = self.position.checked_add(count).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "binary read offset overflow")
        })?;
        Ok(())
    }
}

impl<W: Write> Write for CountingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let count = self.inner.write(buf)?;
        self.advance(count)?;
        Ok(count)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        self.inner.write_all(buf)?;
        self.advance(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

pub struct BinaryWriter {
    file_ds: File,
    offset_ds: File,
    prefetch: bool,
}

impl BinaryWriter {
    pub const CHUNK: usize = 100;
    const BUF_SIZE: usize = 50_000;

    pub fn new(file_name_prefix: &Path) -> io::Result<Self> {
        Self::new_with_threads(file_name_prefix, 1)
    }

    pub(crate) fn new_with_threads(file_name_prefix: &Path, threads: usize) -> io::Result<Self> {
        let file_ds = File::create(append_suffix(file_name_prefix, ".seq"))?;
        let offset_ds = File::create(append_suffix(file_name_prefix, ".off"))?;
        Ok(Self {
            file_ds,
            offset_ds,
            prefetch: threads > 1,
        })
    }

    pub fn to_binary_single_seq(
        &mut self,
        stream: &mut ReadStream<'_, SingleReadSeq>,
        tagger: Option<ReadTagger<'_, SingleReadSeq>>,
    ) -> io::Result<ReadStreamStat> {
        let writer = ReadBinaryWriter::new(tagger.unwrap_or(&idempotent_tagger), false);
        self.to_binary(&writer, stream)
    }

    pub fn to_binary_single(
        &mut self,
        stream: &mut ReadStream<'_, SingleRead>,
        tagger: Option<ReadTagger<'_, SingleRead>>,
    ) -> io::Result<ReadStreamStat> {
        let writer = ReadBinaryWriter::new(tagger.unwrap_or(&trivial_tagger), false);
        self.to_binary(&writer, stream)
    }

    pub fn to_binary_paired(
        &mut self,
        stream: &mut ReadStream<'_, PairedRead>,
        orientation: LibraryOrientation,
        tagger: Option<ReadTagger<'_, SingleRead>>,
    ) -> io::Result<ReadStreamStat> {
        let writer = PairedReadBinaryWriter::new(tagger.unwrap_or(&trivial_tagger), orientation);
        self.to_binary(&writer, stream)
    }

    pub fn to_binary_tell_seq(
        &mut self,
        stream: &mut ReadStream<'_, TellSeqRead>,
        orientation: LibraryOrientation,
        tagger: Option<ReadTagger<'_, TellSeqRead>>,
    ) -> io::Result<ReadStreamStat> {
        let writer = TellSeqBinaryWriter::new(tagger.unwrap_or(&barcode_tagger), orientation);
        self.to_binary(&writer, stream)
    }

    fn to_binary<R: Default + ReadSize + Send>(
        &mut self,
        writer: &impl BinaryRecordWriter<R>,
        stream: &mut ReadStream<'_, R>,
    ) -> io::Result<ReadStreamStat> {
        self.file_ds.set_len(0)?;
        self.offset_ds.set_len(0)?;
        self.file_ds.rewind()?;
        self.offset_ds.rewind()?;

        let result = Self::write_stream(
            BufWriter::new(&mut self.file_ds),
            BufWriter::new(&mut self.offset_ds),
            writer,
            stream,
            self.prefetch,
        );
        if result.is_err() {
            // Invalidate a partial conversion while preserving the original error.
            let _ = self.file_ds.set_len(0);
            let _ = self.offset_ds.set_len(0);
        }
        result
    }

    fn write_stream<R: Default + ReadSize + Send>(
        mut data: BufWriter<&mut File>,
        mut offsets: BufWriter<&mut File>,
        writer: &impl BinaryRecordWriter<R>,
        stream: &mut ReadStream<'_, R>,
        prefetch: bool,
    ) -> io::Result<ReadStreamStat> {
        // Count accepted bytes above the buffer so offsets include records
        // whose bytes have not reached the file yet.
        let mut records = CountingWriter {
            inner: &mut data,
            position: 0,
        };
        let mut stats = ReadStreamStat::default();
        stats.write(&mut records)?;

        let mut write_record = |read: &R| {
            if stats.read_count.is_multiple_of(Self::CHUNK) {
                records.position.write_raw(&mut offsets)?;
            }
            writer.write(&mut records, read)?;
            stats.increase(read);
            Ok(())
        };
        if prefetch {
            read_batches(stream, Self::BUF_SIZE, write_record)?;
        } else {
            let mut read = R::default();
            while !stream.eof() {
                stream.read(&mut read)?;
                write_record(&read)?;
            }
        }

        offsets.flush()?;
        data.rewind()?;
        stats.write(&mut data)?;
        data.flush()?;
        Ok(stats)
    }
}
