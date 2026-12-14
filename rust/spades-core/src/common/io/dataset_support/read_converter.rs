// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::fs;
use std::io::{self, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::io::reads::binary_converter::{BinaryWriter, ReadTagger};
use crate::common::io::reads::binary_streams::{
    BinaryFilePairedStream, BinaryFileSingleStream, BinaryUnmergingPairedStream,
};
use crate::common::io::reads::converting_reader_wrapper::squashing_wrap_list;
use crate::common::io::reads::edge_sequences_reader::EdgeSequencesStream;
use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::io_helper::{
    BinaryPairedStream, BinaryPairedStreams, BinarySingleStream, BinarySingleStreams,
};
use crate::common::io::reads::multifile_reader::{
    multifile_wrap, multifile_wrap_pair, wrap_pairs_in_multifiles,
};
use crate::common::io::reads::rc_reader_wrapper::rc_wrap_list;
use crate::common::io::reads::read_stream::{ReadStream, ReadStreamStat};
use crate::common::io::reads::single_read::SingleRead;
use crate::common::library::library::{DataSet, SequencingLibrary};
use crate::common::library::library_data::LibraryData;
use crate::common::library::library_fwd::LibraryType;

use super::dataset_readers::{
    merged_easy_reader, paired_easy_reader, single_easy_reader, tell_seq_easy_reader,
};

pub type SequencingLibraryT = SequencingLibrary<LibraryData>;

pub struct ReadConverter;

impl ReadConverter {
    const BINARY_FORMAT_VERSION: usize = 14;

    fn check_binary_reads_exist(lib: &SequencingLibraryT) -> io::Result<bool> {
        lib.data()
            .binary_reads_info
            .bin_reads_info_file
            .try_exists()
    }

    pub fn load_lib_if_exists(lib: &mut SequencingLibraryT) -> io::Result<bool> {
        if !Self::check_binary_reads_exist(lib)? {
            return Ok(false);
        }

        let data = lib.data_mut();
        let info = fs::read_to_string(&data.binary_reads_info.bin_reads_info_file)?;
        let mut fields = info.split_ascii_whitespace();
        let version = fields.next().and_then(|field| field.parse::<usize>().ok());
        if version != Some(Self::BINARY_FORMAT_VERSION) {
            return Ok(false);
        }
        let lib_index: usize = parse_info_field(&mut fields, "library index")?;
        if lib_index != data.lib_index {
            return Ok(false);
        }

        let unmerged_read_length = parse_info_field(&mut fields, "unmerged read length")?;
        let merged_read_length = parse_info_field(&mut fields, "merged read length")?;
        let read_count = parse_info_field(&mut fields, "read count")?;
        let total_nucls = parse_info_field(&mut fields, "total nucleotides")?;
        data.unmerged_read_length = unmerged_read_length;
        data.merged_read_length = merged_read_length;
        data.read_count = read_count;
        data.total_nucls = total_nucls;
        data.binary_reads_info.binary_converted = true;
        Ok(true)
    }

    pub fn trivial_tagger(_read: &SingleRead) -> u64 {
        0
    }

    pub fn convert_to_binary(
        lib: &mut SequencingLibraryT,
        flags: FileReadFlags,
        tagger: Option<ReadTagger<'_, SingleRead>>,
    ) -> io::Result<()> {
        Self::convert_to_binary_with_threads(lib, flags, tagger, 1)
    }

    pub(crate) fn convert_to_binary_with_threads(
        lib: &mut SequencingLibraryT,
        flags: FileReadFlags,
        tagger: Option<ReadTagger<'_, SingleRead>>,
        threads: usize,
    ) -> io::Result<()> {
        lib.data_mut().binary_reads_info.binary_converted = false;
        let bin_info = &lib.data().binary_reads_info;
        let info_filename = bin_info.bin_reads_info_file.clone();
        fs::write(&info_filename, b"0 0 0")?;

        let tagger = Some(tagger.unwrap_or(&Self::trivial_tagger));
        let mut read_stat = ReadStreamStat::default();
        let unmerged_read_length;
        let merged_read_length;

        if lib.library_type() == LibraryType::TellSeqReads {
            let mut converter =
                BinaryWriter::new_with_threads(Path::new(&bin_info.paired_read_prefix), threads)?;
            let mut reader = tell_seq_easy_reader(lib, false, 0, false, true, flags)?;
            let mut stats = converter.to_binary_tell_seq(&mut reader, lib.orientation(), None)?;
            stats.read_count = stats.read_count.wrapping_mul(2);
            read_stat.merge(&stats);
            unmerged_read_length = read_stat.max_len;
            merged_read_length = lib.data().merged_read_length;
        } else {
            let mut paired_converter =
                BinaryWriter::new_with_threads(Path::new(&bin_info.paired_read_prefix), threads)?;
            let mut paired_reader = paired_easy_reader(lib, false, 0, false, true, flags)?;
            let mut paired_stats =
                paired_converter.to_binary_paired(&mut paired_reader, lib.orientation(), tagger)?;
            paired_stats.read_count = paired_stats.read_count.wrapping_mul(2);
            read_stat.merge(&paired_stats);

            let mut single_converter =
                BinaryWriter::new_with_threads(Path::new(&bin_info.single_read_prefix), threads)?;
            let mut single_reader = single_easy_reader(lib, false, false, true, flags)?;
            read_stat.merge(&single_converter.to_binary_single(&mut single_reader, tagger)?);
            unmerged_read_length = read_stat.max_len;

            let mut merged_converter =
                BinaryWriter::new_with_threads(Path::new(&bin_info.merged_read_prefix), threads)?;
            let mut merged_reader = merged_easy_reader(lib, false, true, flags)?;
            let merged_stats = merged_converter.to_binary_single(&mut merged_reader, tagger)?;
            merged_read_length = merged_stats.max_len;
            read_stat.merge(&merged_stats);
        }

        let data = lib.data_mut();
        data.unmerged_read_length = unmerged_read_length;
        data.merged_read_length = merged_read_length;
        data.read_count = read_stat.read_count;
        data.total_nucls = read_stat.total_len;
        Self::write_binary_info(&info_filename, data)
    }

    pub fn convert_edge_sequences_to_binary(
        graph: &Graph,
        contigs_output_dir: &Path,
    ) -> io::Result<()> {
        Self::convert_edge_sequences_to_binary_with_threads(graph, contigs_output_dir, 1)
    }

    pub(crate) fn convert_edge_sequences_to_binary_with_threads(
        graph: &Graph,
        contigs_output_dir: &Path,
        threads: usize,
    ) -> io::Result<()> {
        let info_filename = contigs_output_dir.join("contigs_info");
        fs::write(&info_filename, b"0 0 0")?;
        let mut converter =
            BinaryWriter::new_with_threads(&contigs_output_dir.join("contigs"), threads)?;
        let mut stream = ReadStream::new_scoped(EdgeSequencesStream::new(graph));
        let read_stat = converter.to_binary_single_seq(&mut stream, None)?;

        let mut data = LibraryData {
            lib_index: usize::MAX,
            unmerged_read_length: read_stat.max_len,
            merged_read_length: 0,
            read_count: read_stat.read_count,
            total_nucls: read_stat.total_len,
            ..LibraryData::default()
        };
        Self::write_binary_info(&info_filename, &mut data)
    }

    pub(crate) fn write_binary_info(filename: &Path, data: &mut LibraryData) -> io::Result<()> {
        let directory = filename
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let mut info = tempfile::NamedTempFile::new_in(directory)?;
        writeln!(
            info,
            "{} {} {} {} {} {}",
            Self::BINARY_FORMAT_VERSION,
            data.lib_index,
            data.unmerged_read_length,
            data.merged_read_length,
            data.read_count,
            data.total_nucls,
        )?;
        info.persist(filename).map_err(|error| error.error)?;
        data.binary_reads_info.binary_converted = true;
        Ok(())
    }
}

fn parse_info_field<T: std::str::FromStr>(
    fields: &mut std::str::SplitAsciiWhitespace<'_>,
    name: &str,
) -> io::Result<T> {
    fields
        .next()
        .and_then(|field| field.parse::<T>().ok())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid binary-read metadata field: {name}"),
            )
        })
}

pub fn convert_if_needed(
    data: &mut DataSet<LibraryData>,
    flags: FileReadFlags,
    tagger: Option<ReadTagger<'_, SingleRead>>,
) -> io::Result<()> {
    convert_if_needed_with_threads(data, flags, tagger, 1)
}

pub(crate) fn convert_if_needed_with_threads(
    data: &mut DataSet<LibraryData>,
    flags: FileReadFlags,
    tagger: Option<ReadTagger<'_, SingleRead>>,
    threads: usize,
) -> io::Result<()> {
    for lib in data.libraries_mut() {
        if !lib
            .data()
            .binary_reads_info
            .bin_reads_info_file
            .as_os_str()
            .is_empty()
            && !ReadConverter::load_lib_if_exists(lib)?
        {
            ReadConverter::convert_to_binary_with_threads(lib, flags, tagger, threads)?;
        }
    }
    Ok(())
}

pub fn paired_binary_readers(
    lib: &SequencingLibraryT,
    followed_by_rc: bool,
    insert_size: usize,
    include_merged: bool,
    chunk_num: usize,
) -> io::Result<BinaryPairedStreams> {
    let data = lib.data();
    let bin_info = &data.binary_reads_info;
    if !bin_info.binary_converted {
        return Err(unconverted_library());
    }
    let n = if chunk_num == 0 {
        bin_info.chunk_num
    } else {
        chunk_num
    };

    let mut streams = BinaryPairedStreams::default();
    for i in 0..n {
        let mut stream = BinaryPairedStream::new(BinaryFilePairedStream::new(
            Path::new(&bin_info.paired_read_prefix),
            insert_size,
            n,
            i,
        )?);
        if include_merged {
            if data.unmerged_read_length == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unmerged read length is required to read merged pairs",
                ));
            }
            let merged = BinaryUnmergingPairedStream::new(
                Path::new(&bin_info.merged_read_prefix),
                insert_size,
                data.unmerged_read_length,
                n,
                i,
            )?;
            stream = multifile_wrap_pair(stream, BinaryPairedStream::new(merged));
        }
        streams.push_back(stream);
    }
    if followed_by_rc {
        streams = rc_wrap_list(streams);
    }
    Ok(streams)
}

pub fn single_binary_readers(
    lib: &SequencingLibraryT,
    followed_by_rc: bool,
    including_paired_and_merged: bool,
    chunk_num: usize,
) -> io::Result<BinarySingleStreams> {
    let bin_info = &lib.data().binary_reads_info;
    if !bin_info.binary_converted {
        return Err(unconverted_library());
    }
    let n = if chunk_num == 0 {
        bin_info.chunk_num
    } else {
        chunk_num
    };

    let mut single_streams = BinarySingleStreams::default();
    for i in 0..n {
        single_streams.push_back(BinarySingleStream::new(BinaryFileSingleStream::new(
            Path::new(&bin_info.single_read_prefix),
            n,
            i,
        )?));
    }
    if including_paired_and_merged {
        let mut merged_streams = BinarySingleStreams::default();
        for i in 0..n {
            merged_streams.push_back(BinarySingleStream::new(BinaryFileSingleStream::new(
                Path::new(&bin_info.merged_read_prefix),
                n,
                i,
            )?));
        }
        single_streams = wrap_pairs_in_multifiles(single_streams, merged_streams);

        let mut paired_streams = BinaryPairedStreams::default();
        for i in 0..n {
            paired_streams.push_back(BinaryPairedStream::new(BinaryFilePairedStream::new(
                Path::new(&bin_info.paired_read_prefix),
                0,
                n,
                i,
            )?));
        }
        single_streams =
            wrap_pairs_in_multifiles(single_streams, squashing_wrap_list(paired_streams));
    }
    if followed_by_rc {
        single_streams = rc_wrap_list(single_streams);
    }
    Ok(single_streams)
}

pub fn single_binary_readers_for_libs(
    dataset: &DataSet<LibraryData>,
    libs: &[usize],
    followed_by_rc: bool,
    including_paired_reads: bool,
    chunk_num: usize,
) -> io::Result<BinarySingleStreams> {
    let get_lib = |index: usize| {
        dataset.libraries().get(index).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("library index {index} out of bounds"),
            )
        })
    };
    let &first = libs
        .first()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "no read libraries selected"))?;
    let chunk_num = if chunk_num == 0 {
        get_lib(first)?.data().binary_reads_info.chunk_num
    } else {
        chunk_num
    };

    let mut streams = Vec::with_capacity(chunk_num);
    streams.resize_with(chunk_num, BinarySingleStreams::default);
    for &index in libs {
        let lib_streams = single_binary_readers(
            get_lib(index)?,
            followed_by_rc,
            including_paired_reads,
            chunk_num,
        )?;
        for (portion, stream) in streams.iter_mut().zip(lib_streams) {
            portion.push_back(stream);
        }
    }

    let mut joint_streams = BinarySingleStreams::default();
    for portion in streams {
        joint_streams.push_back(multifile_wrap(portion));
    }
    Ok(joint_streams)
}

fn unconverted_library() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "Library was not converted to binary, cannot produce binary stream",
    )
}
