use std::collections::VecDeque;
use std::io;
use std::path::{Path, PathBuf};

use crate::common::{
    configs::launch_info::init_libs,
    io::{
        dataset_support::read_converter::{ReadConverter, SequencingLibraryT},
        reads::{
            binary_converter::BinaryWriter,
            longest_valid_wrapper::longest_valid_wrap,
            paired_read::PairedRead,
            read_stream::{ReadSize, ReadStream, ReadStreamSource, ReadStreamStat},
            single_read::SingleRead,
        },
    },
    library::{library::DataSet, library_data::LibraryData, library_fwd::LibraryType},
};
use crate::projects::spades::pipeline::spades_pipeline::{
    options_storage::{InputFile, ReadFormat},
    stages::spades_stage::{READS_TO_SAMPLE, get_max_reads_length},
};

use super::{AssemblyError, Orientation, invalid_input};

/// Fill an empty reusable buffer with the next batch from a one-shot source.
/// An empty successful fill ends the stream.
pub trait ReadSource: Send {
    fn fill_batch(&mut self, batch: &mut ReadBatch) -> io::Result<()>;
}

const BATCH_RECORDS: usize = 1_024;

enum ReadRecord {
    Single(SingleRead),
    Pair(PairedRead),
}

/// The buffer supplied to a custom read source. One record is one read or one pair.
pub struct ReadBatch {
    paired: bool,
    first_record: usize,
    records: VecDeque<ReadRecord>,
}

impl ReadBatch {
    fn new(paired: bool) -> Self {
        Self {
            paired,
            first_record: 1,
            records: VecDeque::with_capacity(BATCH_RECORDS),
        }
    }

    /// The maximum number of records to supply per call.
    pub const fn target_records(&self) -> usize {
        BATCH_RECORDS
    }

    pub fn push_single(&mut self, bases: &[u8], qualities: Option<&[u8]>) -> io::Result<()> {
        self.check_kind(false)?;
        let read = self.make_read(bases, qualities)?;
        self.records.push_back(ReadRecord::Single(read));
        Ok(())
    }

    pub fn push_pair(
        &mut self,
        left: &[u8],
        left_qualities: Option<&[u8]>,
        right: &[u8],
        right_qualities: Option<&[u8]>,
    ) -> io::Result<()> {
        self.check_kind(true)?;
        let left = self.make_read(left, left_qualities)?;
        let right = self.make_read(right, right_qualities)?;
        self.records
            .push_back(ReadRecord::Pair(PairedRead::new(left, right, 0)));
        Ok(())
    }

    fn check_kind(&self, paired: bool) -> io::Result<()> {
        if self.paired != paired {
            return Err(self.record_error("read kind does not match the library"));
        }
        if self.records.len() == BATCH_RECORDS {
            return Err(self.record_error("read batch exceeds target_records()"));
        }
        Ok(())
    }

    fn make_read(&self, bases: &[u8], qualities: Option<&[u8]>) -> io::Result<SingleRead> {
        if bases.is_empty()
            || bases
                .iter()
                .any(|base| !b"ACGTRYSWKMBDHVNU".contains(&base.to_ascii_uppercase()))
        {
            return Err(self.record_error("expected a nonempty ASCII nucleotide sequence"));
        }
        if qualities.is_some_and(|q| q.len() != bases.len() || q.iter().any(|&v| v > 93)) {
            return Err(self
                .record_error("numeric Phred qualities must match the sequence and be in 0..=93"));
        }
        SingleRead::with_quality(
            Vec::new(),
            Vec::new(),
            bases.to_vec(),
            qualities.unwrap_or_default().to_vec(),
            (0, 0),
            true,
        )
    }

    fn record_error(&self, message: &str) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "record {}: {message}",
                self.first_record + self.records.len()
            ),
        )
    }
}

enum Input<'a> {
    Fastq(PathBuf, PathBuf),
    Custom(Box<dyn ReadSource + 'a>),
}

/// A single-end or paired-end short-read library.
pub struct Library<'a> {
    orientation: Orientation,
    paired: bool,
    input: Input<'a>,
}

impl<'a> Library<'a> {
    pub fn paired_fastq(
        orientation: Orientation,
        left: impl Into<PathBuf>,
        right: impl Into<PathBuf>,
    ) -> Self {
        Self {
            orientation,
            paired: true,
            input: Input::Fastq(left.into(), right.into()),
        }
    }

    pub fn paired_end(orientation: Orientation, source: impl ReadSource + 'a) -> Self {
        Self {
            orientation,
            paired: true,
            input: Input::Custom(Box::new(source)),
        }
    }

    pub fn single_end(source: impl ReadSource + 'a) -> Self {
        Self {
            orientation: Orientation::Undefined,
            paired: false,
            input: Input::Custom(Box::new(source)),
        }
    }

    pub fn single_end_from_iter<S: AsRef<[u8]>>(
        reads: impl IntoIterator<Item = S, IntoIter: Send + 'a>,
    ) -> Self {
        Self::single_end(SequenceReads(reads.into_iter()))
    }

    pub fn paired_end_from_iter<L: AsRef<[u8]>, R: AsRef<[u8]>>(
        orientation: Orientation,
        pairs: impl IntoIterator<Item = (L, R), IntoIter: Send + 'a>,
    ) -> Self {
        Self::paired_end(orientation, SequencePairs(pairs.into_iter()))
    }
}

struct SequenceReads<I>(I);

impl<I: Iterator<Item: AsRef<[u8]>> + Send> ReadSource for SequenceReads<I> {
    fn fill_batch(&mut self, batch: &mut ReadBatch) -> io::Result<()> {
        for sequence in self.0.by_ref().take(batch.target_records()) {
            batch.push_single(sequence.as_ref(), None)?;
        }
        Ok(())
    }
}

struct SequencePairs<I>(I);

impl<L: AsRef<[u8]>, R: AsRef<[u8]>, I: Iterator<Item = (L, R)> + Send> ReadSource
    for SequencePairs<I>
{
    fn fill_batch(&mut self, batch: &mut ReadBatch) -> io::Result<()> {
        for (left, right) in self.0.by_ref().take(batch.target_records()) {
            batch.push_pair(left.as_ref(), None, right.as_ref(), None)?;
        }
        Ok(())
    }
}

/// An ordered collection of input libraries.
#[derive(Default)]
pub struct ReadDataset<'a> {
    libraries: Vec<Library<'a>>,
}

impl<'a> ReadDataset<'a> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_library(mut self, library: Library<'a>) -> Self {
        self.libraries.push(library);
        self
    }

    pub(super) fn validate(&self, meta: bool) -> io::Result<()> {
        if self.libraries.is_empty() {
            return Err(invalid_input("at least one short-read library is required"));
        }
        if meta && (self.libraries.len() != 1 || !self.libraries[0].paired) {
            return Err(invalid_input(
                "metaSPAdes requires exactly one paired-end library",
            ));
        }
        Ok(())
    }

    pub(super) fn prepare(
        self,
        threads: usize,
        binary_path: &Path,
    ) -> Result<(DataSet<LibraryData>, usize), AssemblyError> {
        let inputs = self.libraries;
        let mut reads = DataSet::default();
        for (index, input) in inputs.iter().enumerate() {
            let mut lib = SequencingLibraryT::default();
            lib.set_number(
                u32::try_from(index + 1).map_err(|_| {
                    AssemblyError::Options(invalid_input("too many read libraries"))
                })?,
            );
            lib.set_type(if input.paired {
                LibraryType::PairedEnd
            } else {
                LibraryType::SingleReads
            });
            lib.set_orientation(match input.orientation {
                Orientation::Undefined if input.paired => Orientation::Fr,
                orientation => orientation,
            });
            if let Input::Fastq(left, right) = &input.input {
                lib.push_back_paired(left, right);
            }
            reads.push_back(lib);
        }
        init_libs(&mut reads, threads, binary_path).map_err(AssemblyError::Scratch)?;
        let mut max_length = 0;
        for (index, (input, lib)) in inputs.into_iter().zip(reads.libraries_mut()).enumerate() {
            let length = match input.input {
                Input::Fastq(left, right) => sampled_fastq_length(left)
                    .and_then(|left| sampled_fastq_length(right).map(|right| left.max(right))),
                Input::Custom(mut source) => pack_library(lib, source.as_mut(), input.paired),
            }
            .map_err(|source| AssemblyError::Input {
                library: index + 1,
                source,
            })?;
            max_length = max_length.max(length);
        }
        Ok((reads, max_length))
    }
}

fn sampled_fastq_length(path: PathBuf) -> io::Result<usize> {
    let format = match ReadFormat::from_path(&path) {
        Some(ReadFormat::FastqGzip) => ReadFormat::FastqGzip,
        // The API declares the format, without requiring a FASTQ extension.
        _ if path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz")) =>
        {
            ReadFormat::FastqGzip
        }
        _ => ReadFormat::Fastq,
    };
    get_max_reads_length(
        &InputFile {
            path,
            format: Some(format),
        },
        READS_TO_SAMPLE,
    )
}

fn pack_library(
    library: &mut SequencingLibraryT,
    source: &mut dyn ReadSource,
    paired: bool,
) -> io::Result<usize> {
    let bin = &library.data().binary_reads_info;
    let mut pair_writer = BinaryWriter::new(Path::new(&bin.paired_read_prefix))?;
    let mut single_writer = BinaryWriter::new(Path::new(&bin.single_read_prefix))?;
    let mut merged_writer = BinaryWriter::new(Path::new(&bin.merged_read_prefix))?;
    let (stats, max_length) = if paired {
        let mut max_length = 0;
        let mut stream = longest_valid_wrap(ReadStream::new_scoped(BatchStream::new(
            source,
            true,
            &mut max_length,
        )));
        let mut stats = pair_writer.to_binary_paired(&mut stream, library.orientation(), None)?;
        drop(stream);
        stats.read_count = stats.read_count.saturating_mul(2);
        single_writer.to_binary_single(&mut ReadStream::default(), None)?;
        (stats, max_length)
    } else {
        let mut max_length = 0;
        let mut stream = longest_valid_wrap(ReadStream::new_scoped(BatchStream::new(
            source,
            false,
            &mut max_length,
        )));
        let stats = single_writer.to_binary_single(&mut stream, None)?;
        drop(stream);
        pair_writer.to_binary_paired(&mut ReadStream::default(), Orientation::Undefined, None)?;
        (stats, max_length)
    };
    merged_writer.to_binary_single(&mut ReadStream::default(), None)?;
    if max_length == 0 {
        return Err(invalid_input("read source returned no records"));
    }
    write_read_metadata(library, stats)?;
    Ok(max_length)
}

fn write_read_metadata(library: &mut SequencingLibraryT, stats: ReadStreamStat) -> io::Result<()> {
    let data = library.data_mut();
    let info_file = data.binary_reads_info.bin_reads_info_file.clone();
    data.unmerged_read_length = stats.max_len;
    data.read_count = stats.read_count;
    data.total_nucls = stats.total_len;
    ReadConverter::write_binary_info(&info_file, data)
}

struct BatchStream<'a> {
    source: &'a mut dyn ReadSource,
    batch: ReadBatch,
    consumed: usize,
    eof: bool,
    pending_error: Option<io::Error>,
    max_length: &'a mut usize,
}

impl<'a> BatchStream<'a> {
    fn new(source: &'a mut dyn ReadSource, paired: bool, max_length: &'a mut usize) -> Self {
        Self {
            source,
            batch: ReadBatch::new(paired),
            consumed: 0,
            eof: false,
            pending_error: None,
            max_length,
        }
    }
}

trait FromReadRecord: ReadSize + Send {
    fn from_read_record(record: ReadRecord) -> io::Result<Self>
    where
        Self: Sized;
}

impl FromReadRecord for SingleRead {
    fn from_read_record(record: ReadRecord) -> io::Result<Self> {
        match record {
            ReadRecord::Single(read) => Ok(read),
            ReadRecord::Pair(_) => Err(invalid_input("expected a single read")),
        }
    }
}

impl FromReadRecord for PairedRead {
    fn from_read_record(record: ReadRecord) -> io::Result<Self> {
        match record {
            ReadRecord::Pair(read) => Ok(read),
            ReadRecord::Single(_) => Err(invalid_input("expected a read pair")),
        }
    }
}

impl<R: FromReadRecord> ReadStreamSource<R> for BatchStream<'_> {
    fn is_open(&self) -> bool {
        !self.eof
    }

    fn eof(&mut self) -> bool {
        if self.eof || self.pending_error.is_some() || !self.batch.records.is_empty() {
            return self.eof;
        }
        self.batch.first_record = self.consumed + 1;
        if let Err(error) = self.source.fill_batch(&mut self.batch) {
            self.pending_error = Some(error);
            return false;
        }
        self.eof = self.batch.records.is_empty();
        self.eof
    }

    fn read(&mut self, value: &mut R) -> io::Result<()> {
        if let Some(error) = self.pending_error.take() {
            return Err(error);
        }
        let record = self.batch.records.pop_front().ok_or_else(|| {
            io::Error::new(io::ErrorKind::UnexpectedEof, "custom source exhausted")
        })?;
        *value = R::from_read_record(record)?;
        if self.consumed < READS_TO_SAMPLE {
            *self.max_length = (*self.max_length).max(value.size());
        }
        self.consumed += 1;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.eof = true;
        self.batch.records.clear();
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "custom read sources are one-shot",
        ))
    }
}
