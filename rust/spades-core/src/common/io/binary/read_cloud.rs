// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::barcode_index::barcode_index::FrameBarcodeIndex;

use super::{
    BinIStream, BinOStream, bin_read, bin_write,
    io_base::{IoSingle, IoSingleCodec, IoTraits},
};

pub struct BarcodeMapperCodec;
pub type BarcodeMapperIo = IoSingle<BarcodeMapperCodec>;

impl Default for BarcodeMapperIo {
    fn default() -> Self {
        Self::new("barcode index", ".bmap", BarcodeMapperCodec)
    }
}

impl IoSingleCodec<FrameBarcodeIndex> for BarcodeMapperCodec {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        index: &FrameBarcodeIndex,
    ) -> io::Result<()> {
        let stream = stream.stream();
        bin_write(stream, &index.get_frame_size())?;
        index.bin_write(stream)
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        index: &mut FrameBarcodeIndex,
    ) -> io::Result<()> {
        let stream = stream.stream();
        let size = bin_read(stream)?;
        if size == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid barcode frame size",
            ));
        }
        let mut loaded = FrameBarcodeIndex::new(size);
        loaded.bin_read(stream)?;
        *index = loaded;
        Ok(())
    }
}

impl IoTraits for FrameBarcodeIndex {
    type Io = BarcodeMapperIo;
}
