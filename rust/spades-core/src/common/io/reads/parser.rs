// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.
// Original source by Mariya Fomkina.

use std::io;
use std::path::Path;

use crate::common::io::sam::bam_parser::BamParser;
#[cfg(all(unix, feature = "sra"))]
use crate::common::io::sra::sra_parser::SraParser;

use super::fasta_fastq_gz_parser::FastaFastqGzParser;
use super::file_read_flags::FileReadFlags;
use super::read_stream::ReadStream;
use super::single_read::SingleRead;

/// A format-selected source of single reads.
pub type Parser = ReadStream<'static, SingleRead>;

pub fn select_parser(filename: &Path, flags: FileReadFlags) -> io::Result<Parser> {
    let extension = filename.extension();
    if extension.is_some_and(|ext| ext == "bam") {
        Ok(Parser::new(BamParser::new(filename, flags)?))
    } else if extension.is_some_and(|ext| ext.eq_ignore_ascii_case("sra")) {
        #[cfg(all(unix, feature = "sra"))]
        return Ok(Parser::new(SraParser::new(filename, flags)?));
        #[cfg(not(all(unix, feature = "sra")))]
        return Err(sra_unsupported());
    } else {
        Ok(Parser::new(FastaFastqGzParser::new(filename, flags)?))
    }
}

#[cfg(not(all(unix, feature = "sra")))]
pub(crate) fn sra_unsupported() -> io::Error {
    let message = if cfg!(unix) {
        "SRA input requires a build with the `sra` Cargo feature"
    } else {
        "The NCBI VDB/NGS SRA reader is unavailable on this platform"
    };
    io::Error::new(io::ErrorKind::Unsupported, message)
}
