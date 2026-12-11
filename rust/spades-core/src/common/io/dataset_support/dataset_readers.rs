// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::io_helper::{
    PairedStream, PairedStreams, SingleStream, SingleStreams, TellSeqStream, TellSeqStreams,
    easy_stream, interleaved_paired_easy_stream, paired_easy_stream, tell_seq_easy_stream,
};
use crate::common::io::reads::multifile_reader::multifile_wrap;
use crate::common::library::library::SequencingLibraryBase;

pub fn paired_easy_reader(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<PairedStream> {
    Ok(multifile_wrap(paired_easy_readers(
        lib,
        followed_by_rc,
        insert_size,
        use_orientation,
        handle_ns,
        flags,
    )?))
}

pub fn tell_seq_easy_reader(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<TellSeqStream> {
    Ok(multifile_wrap(tell_seq_easy_readers(
        lib,
        followed_by_rc,
        insert_size,
        use_orientation,
        handle_ns,
        flags,
    )?))
}

pub fn paired_easy_readers(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<PairedStreams> {
    let mut streams = PairedStreams::default();
    for (first, second) in lib.paired_reads() {
        streams.push_back(paired_easy_stream(
            first,
            second,
            followed_by_rc,
            insert_size,
            use_orientation,
            handle_ns,
            lib.orientation(),
            flags,
        )?);
    }
    for path in lib.interlaced_reads() {
        streams.push_back(interleaved_paired_easy_stream(
            path,
            followed_by_rc,
            insert_size,
            use_orientation,
            handle_ns,
            lib.orientation(),
            flags,
        )?);
    }
    Ok(streams)
}

pub fn tell_seq_easy_readers(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    insert_size: usize,
    use_orientation: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<TellSeqStreams> {
    let mut streams = TellSeqStreams::default();
    let aux_paths = lib.aux_reads();
    if !lib.has_aux() || aux_paths.len() < lib.paired_reads().len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "index stream must be specified for TellSeq reads",
        ));
    }
    for ((first, second), aux) in lib.paired_reads().zip(aux_paths) {
        streams.push_back(tell_seq_easy_stream(
            first,
            second,
            aux,
            followed_by_rc,
            insert_size,
            use_orientation,
            handle_ns,
            lib.orientation(),
            flags,
        )?);
    }
    Ok(streams)
}

pub fn single_easy_readers(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    including_paired_reads: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<SingleStreams> {
    let mut streams = SingleStreams::default();
    if including_paired_reads {
        for path in lib.reads() {
            streams.push_back(easy_stream(path, followed_by_rc, handle_ns, flags)?);
        }
    } else {
        for path in lib.single_reads() {
            streams.push_back(easy_stream(path, followed_by_rc, handle_ns, flags)?);
        }
    }
    Ok(streams)
}

pub fn single_easy_reader(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    including_paired_reads: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<SingleStream> {
    Ok(multifile_wrap(single_easy_readers(
        lib,
        followed_by_rc,
        including_paired_reads,
        handle_ns,
        flags,
    )?))
}

pub fn merged_easy_readers(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<SingleStreams> {
    let mut streams = SingleStreams::default();
    for path in lib.merged_reads() {
        streams.push_back(easy_stream(path, followed_by_rc, handle_ns, flags)?);
    }
    Ok(streams)
}

pub fn merged_easy_reader(
    lib: &SequencingLibraryBase,
    followed_by_rc: bool,
    handle_ns: bool,
    flags: FileReadFlags,
) -> io::Result<SingleStream> {
    Ok(multifile_wrap(merged_easy_readers(
        lib,
        followed_by_rc,
        handle_ns,
        flags,
    )?))
}
