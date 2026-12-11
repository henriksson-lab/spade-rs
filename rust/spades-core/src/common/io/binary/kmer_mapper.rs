// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::alignment::kmer_mapper::KmerMapper;

use super::io_base::{IoSingle, IoSingleCodec, IoTraits};
use super::{BinIStream, BinOStream};

pub struct KmerMapperCodec;
pub type KmerMapperIo = IoSingle<KmerMapperCodec>;

impl Default for KmerMapperIo {
    fn default() -> Self {
        Self::new("kmer mapper", ".kmm", KmerMapperCodec)
    }
}

impl IoTraits for KmerMapper {
    type Io = KmerMapperIo;
}

impl IoSingleCodec<KmerMapper> for KmerMapperCodec {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        mapper: &KmerMapper,
    ) -> io::Result<()> {
        stream.write(&mapper.k())?;
        mapper.bin_write(&mut stream.stream())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        mapper: &mut KmerMapper,
    ) -> io::Result<()> {
        let k = stream.read::<u32>()?;
        if k != mapper.k() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("k-mer mapper checkpoint has k={k}, expected {}", mapper.k()),
            ));
        }
        // The mapper installs a fresh state only after decoding succeeds.
        mapper.bin_read(&mut stream.stream())
    }
}
