// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::path::Path;

use crate::common::alignment::long_read_storage::LongReadContainer;

use super::io_base::{IoBase, IoCollection, IoSingleDefault, IoStream, IoTraits};
use super::{BinIStream, BinOStream};

pub struct LongReadsIo {
    components: IoCollection<IoSingleDefault>,
}

impl Default for LongReadsIo {
    fn default() -> Self {
        Self {
            components: IoCollection::new(IoSingleDefault::from_serializer("path storage", ".mpr")),
        }
    }
}

impl IoTraits for LongReadContainer {
    type Io = LongReadsIo;
}

impl IoBase<LongReadContainer> for LongReadsIo {
    fn save(&mut self, basename: &Path, value: &LongReadContainer) -> io::Result<()> {
        self.components.save(basename, value.as_slice())
    }

    fn load(&mut self, basename: &Path, value: &mut LongReadContainer) -> io::Result<bool> {
        self.components.load(basename, value.as_mut_slice())
    }
}

impl IoStream<LongReadContainer> for LongReadsIo {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &LongReadContainer,
    ) -> io::Result<()> {
        self.components.write(stream, value.as_slice())
    }

    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut LongReadContainer,
    ) -> io::Result<bool> {
        self.components.read(stream, value.as_mut_slice())
    }
}
