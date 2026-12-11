// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::path::Path;

use crate::common::library::library_fwd::LibraryOrientation;

use super::file_read_flags::FileReadFlags;
use super::file_reader::FileReadStream;
use super::longest_valid_wrapper::longest_valid_wrap;
use super::paired_read::{PairedRead, PairedReadSeq, TellSeqRead};
use super::paired_readers::{
    InterleavingPairedReadStream, SeparatePairedReadStream, TellSeqReadStream,
};
use super::rc_reader_wrapper::{OrientationChangingWrapper, rc_wrap};
use super::read_stream::ReadStream;
use super::read_stream_vector::ReadStreamList;
use super::single_read::{SingleRead, SingleReadSeq};

pub type SingleStream = ReadStream<'static, SingleRead>;
pub type SingleStreams = ReadStreamList<'static, SingleRead>;
pub type PairedStream = ReadStream<'static, PairedRead>;
pub type PairedStreams = ReadStreamList<'static, PairedRead>;
pub type TellSeqStream = ReadStream<'static, TellSeqRead>;
pub type TellSeqStreams = ReadStreamList<'static, TellSeqRead>;
pub type BinarySingleStream = ReadStream<'static, SingleReadSeq>;
pub type BinarySingleStreams = ReadStreamList<'static, SingleReadSeq>;
pub type BinaryPairedStream = ReadStream<'static, PairedReadSeq>;
pub type BinaryPairedStreams = ReadStreamList<'static, PairedReadSeq>;

pub fn easy_stream(
    filename: &Path,
    followed_by_rc: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<SingleStream> {
    let mut reader = SingleStream::new(FileReadStream::new(filename, flags)?);
    if handle_ns {
        reader = longest_valid_wrap(reader);
    }
    if followed_by_rc {
        reader = rc_wrap(reader);
    }
    Ok(reader)
}

pub fn easy_wrap_paired_stream(
    mut reader: PairedStream,
    followed_by_rc: bool,
    orientation: LibraryOrientation,
    handle_ns: bool,
) -> PairedStream {
    if orientation != LibraryOrientation::Undefined {
        reader = PairedStream::new(OrientationChangingWrapper::new(reader, orientation));
    }
    if handle_ns {
        reader = longest_valid_wrap(reader);
    }
    if followed_by_rc {
        reader = rc_wrap(reader);
    }
    reader
}

fn easy_wrap_tell_seq_stream(
    mut reader: TellSeqStream,
    followed_by_rc: bool,
    orientation: LibraryOrientation,
    handle_ns: bool,
) -> TellSeqStream {
    if orientation != LibraryOrientation::Undefined {
        reader = TellSeqStream::new(OrientationChangingWrapper::new(reader, orientation));
    }
    if handle_ns {
        reader = longest_valid_wrap(reader);
    }
    if followed_by_rc {
        reader = rc_wrap(reader);
    }
    reader
}

pub fn paired_easy_stream(
    filename1: &Path,
    filename2: &Path,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    orientation: LibraryOrientation,
    flags: FileReadFlags,
) -> io::Result<PairedStream> {
    let reader = SeparatePairedReadStream::new(filename1, filename2, insert_size, flags)?;
    let orientation = if use_orientation {
        orientation
    } else {
        LibraryOrientation::Undefined
    };
    Ok(easy_wrap_paired_stream(
        PairedStream::new(reader),
        followed_by_rc,
        orientation,
        handle_ns,
    ))
}

pub fn tell_seq_easy_stream(
    filename1: &Path,
    filename2: &Path,
    aux: &Path,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    orientation: LibraryOrientation,
    flags: FileReadFlags,
) -> io::Result<TellSeqStream> {
    let reader = TellSeqReadStream::new(filename1, filename2, aux, insert_size, flags)?;
    let orientation = if use_orientation {
        orientation
    } else {
        LibraryOrientation::Undefined
    };
    Ok(easy_wrap_tell_seq_stream(
        TellSeqStream::new(reader),
        followed_by_rc,
        orientation,
        handle_ns,
    ))
}

pub fn interleaved_paired_easy_stream(
    filename: &Path,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    orientation: LibraryOrientation,
    flags: FileReadFlags,
) -> io::Result<PairedStream> {
    let reader = InterleavingPairedReadStream::new(filename, insert_size, flags)?;
    let orientation = if use_orientation {
        orientation
    } else {
        LibraryOrientation::Undefined
    };
    Ok(easy_wrap_paired_stream(
        PairedStream::new(reader),
        followed_by_rc,
        orientation,
        handle_ns,
    ))
}
