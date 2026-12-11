// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::marker::PhantomData;
use std::path::Path;

use crate::common::library::library_fwd::LibraryOrientation;
use crate::common::sequence::sequence::Sequence;

use super::header_naming::{
    DEFAULT_CONTIG_PREFIX, add_cluster_id, make_contig_id_with_coverage, make_contig_id_with_length,
};
use super::orientation::{ReverseComplement, get_rc_flags};
use super::paired_read::UniversalPairedRead;
use super::single_read::{SingleRead, SingleReadSeq};

pub const DEFAULT_WRAP_WIDTH: usize = 60;

pub fn write_wrapped<W: Write + ?Sized>(
    sequence: &[u8],
    stream: &mut W,
    max_width: usize,
) -> io::Result<()> {
    if max_width == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "FASTA wrap width must be positive",
        ));
    }
    for line in sequence.chunks(max_width) {
        stream.write_all(line)?;
        stream.write_all(b"\n")?;
    }
    Ok(())
}

pub struct OSequenceStream {
    stream: BufWriter<File>,
    id: usize,
}

impl OSequenceStream {
    pub fn new(filename: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self {
            stream: BufWriter::new(File::create(filename)?),
            id: 1,
        })
    }

    fn write_named(&mut self, sequence: &[u8], name: String) -> io::Result<()> {
        self.id += 1;
        FastaWriter::write_named(&mut self.stream, name.as_bytes(), sequence)
    }

    pub fn write(&mut self, sequence: &[u8]) -> io::Result<()> {
        self.write_named(
            sequence,
            make_contig_id_with_length(self.id, sequence.len(), DEFAULT_CONTIG_PREFIX),
        )
    }

    pub fn write_sequence(&mut self, sequence: &Sequence) -> io::Result<()> {
        self.write(sequence.str().as_bytes())
    }

    pub fn close(mut self) -> io::Result<()> {
        self.stream.flush()
    }
}

pub struct OSequenceStreamCov {
    base: OSequenceStream,
    coverage: f64,
}

impl OSequenceStreamCov {
    pub fn new(filename: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self {
            base: OSequenceStream::new(filename)?,
            coverage: 0.0,
        })
    }

    pub fn set_coverage(&mut self, coverage: f64) {
        self.coverage = coverage;
    }

    pub fn write(&mut self, sequence: &[u8]) -> io::Result<()> {
        self.base.write_named(
            sequence,
            make_contig_id_with_coverage(
                self.base.id,
                sequence.len(),
                self.coverage,
                DEFAULT_CONTIG_PREFIX,
            ),
        )
    }

    pub fn write_sequence(&mut self, sequence: &Sequence) -> io::Result<()> {
        self.write(sequence.str().as_bytes())
    }

    pub fn close(self) -> io::Result<()> {
        self.base.close()
    }
}

pub struct OSequenceStreamBgc {
    base: OSequenceStream,
    cluster: usize,
    candidate: usize,
    domains: usize,
}

impl OSequenceStreamBgc {
    pub fn new(filename: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self {
            base: OSequenceStream::new(filename)?,
            cluster: 0,
            candidate: 0,
            domains: 0,
        })
    }

    pub fn set_cluster(&mut self, cluster: usize, candidate: usize, domains: usize) {
        self.cluster = cluster;
        self.candidate = candidate;
        self.domains = domains;
    }

    pub fn write(&mut self, sequence: &[u8]) -> io::Result<()> {
        let name = make_contig_id_with_length(self.base.id, sequence.len(), DEFAULT_CONTIG_PREFIX);
        self.base.write_named(
            sequence,
            add_cluster_id(&name, self.cluster, self.candidate, self.domains),
        )
    }

    pub fn write_sequence(&mut self, sequence: &Sequence) -> io::Result<()> {
        self.write(sequence.str().as_bytes())
    }

    pub fn close(self) -> io::Result<()> {
        self.base.close()
    }
}

pub trait RecordWriter<T> {
    fn write<W: Write + ?Sized>(stream: &mut W, read: &T) -> io::Result<()>;
}

pub struct FastaWriter;

impl FastaWriter {
    pub fn write_named<W: Write + ?Sized>(
        stream: &mut W,
        name: &[u8],
        sequence: &[u8],
    ) -> io::Result<()> {
        stream.write_all(b">")?;
        stream.write_all(name)?;
        stream.write_all(b"\n")?;
        write_wrapped(sequence, stream, DEFAULT_WRAP_WIDTH)
    }
}

impl RecordWriter<SingleRead> for FastaWriter {
    fn write<W: Write + ?Sized>(stream: &mut W, read: &SingleRead) -> io::Result<()> {
        Self::write_named(stream, read.name(), read.get_sequence_string())
    }
}

impl RecordWriter<SingleReadSeq> for FastaWriter {
    fn write<W: Write + ?Sized>(stream: &mut W, read: &SingleReadSeq) -> io::Result<()> {
        writeln!(stream, ">\n{}", read.sequence())
    }
}

pub struct FastqWriter;

impl FastqWriter {
    fn write_named<W: Write + ?Sized>(
        stream: &mut W,
        name: &[u8],
        sequence: &[u8],
        quality: &[u8],
    ) -> io::Result<()> {
        stream.write_all(b"@")?;
        stream.write_all(name)?;
        stream.write_all(b"\n")?;
        stream.write_all(sequence)?;
        stream.write_all(b"\n+\n")?;
        stream.write_all(quality)?;
        stream.write_all(b"\n")
    }
}

impl RecordWriter<SingleRead> for FastqWriter {
    fn write<W: Write + ?Sized>(stream: &mut W, read: &SingleRead) -> io::Result<()> {
        Self::write_named(
            stream,
            read.name(),
            read.get_sequence_string(),
            &read.get_phred_quality_string(),
        )
    }
}

impl RecordWriter<SingleReadSeq> for FastqWriter {
    fn write<W: Write + ?Sized>(stream: &mut W, read: &SingleReadSeq) -> io::Result<()> {
        let sequence = read.sequence().str();
        let quality = vec![b'#'; sequence.len()];
        Self::write_named(stream, b"", sequence.as_bytes(), &quality)
    }
}

pub struct OReadStream<F, W = BufWriter<File>> {
    stream: W,
    writer: PhantomData<F>,
}

impl<F> OReadStream<F> {
    pub fn new(filename: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::from_writer(BufWriter::new(File::create(filename)?)))
    }
}

impl<F, W: Write> OReadStream<F, W> {
    pub fn from_writer(stream: W) -> Self {
        Self {
            stream,
            writer: PhantomData,
        }
    }

    pub fn write<T>(&mut self, read: &T) -> io::Result<()>
    where
        F: RecordWriter<T>,
    {
        F::write(&mut self.stream, read)
    }

    pub fn close(mut self) -> io::Result<()> {
        self.stream.flush()
    }
}

pub type OFastaReadStream = OReadStream<FastaWriter>;
pub type OFastqReadStream = OReadStream<FastqWriter>;

pub struct OPairedReadStream<F, W = BufWriter<File>> {
    left: OReadStream<F, W>,
    right: OReadStream<F, W>,
    rc_left: bool,
    rc_right: bool,
}

impl<F> OPairedReadStream<F> {
    pub fn new(
        left: impl AsRef<Path>,
        right: impl AsRef<Path>,
        orientation: LibraryOrientation,
    ) -> io::Result<Self> {
        let (rc_left, rc_right) = get_rc_flags(orientation);
        Ok(Self {
            left: OReadStream::new(left)?,
            right: OReadStream::new(right)?,
            rc_left,
            rc_right,
        })
    }
}

impl<F, W: Write> OPairedReadStream<F, W> {
    pub fn write<T: ReverseComplement>(&mut self, read: &UniversalPairedRead<T>) -> io::Result<()>
    where
        F: RecordWriter<T>,
    {
        if self.rc_left {
            self.left.write(&read.first().reverse_complement())?;
        } else {
            self.left.write(read.first())?;
        }
        if self.rc_right {
            self.right.write(&read.second().reverse_complement())
        } else {
            self.right.write(read.second())
        }
    }

    pub fn close(self) -> io::Result<()> {
        let left = self.left.close();
        let right = self.right.close();
        left.and(right)
    }
}

pub type OFastaPairedStream = OPairedReadStream<FastaWriter>;
pub type OFastqPairedStream = OPairedReadStream<FastqWriter>;
