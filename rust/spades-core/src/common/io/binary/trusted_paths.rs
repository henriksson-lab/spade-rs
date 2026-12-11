// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::path::Path;

pub use crate::common::assembly_graph::paths::bidirectional_path::{
    GappedPathStorage, TrustedPathsContainer,
};

use super::io_base::{IoBase, IoCollection, IoSingleDefault, IoStream, IoTraits};
use super::{BinIStream, BinOStream};

pub struct TrustedPathsIo {
    components: IoCollection<IoSingleDefault>,
}

impl Default for TrustedPathsIo {
    fn default() -> Self {
        Self {
            components: IoCollection::new(IoSingleDefault::from_serializer(
                "trusted paths storage",
                ".bdp",
            )),
        }
    }
}

impl IoTraits for TrustedPathsContainer {
    type Io = TrustedPathsIo;
}

impl IoBase<TrustedPathsContainer> for TrustedPathsIo {
    fn save(&mut self, basename: &Path, value: &TrustedPathsContainer) -> io::Result<()> {
        self.components.save(basename, value.as_slice())
    }

    fn load(&mut self, basename: &Path, value: &mut TrustedPathsContainer) -> io::Result<bool> {
        self.components.load(basename, value.as_mut_slice())
    }
}

impl IoStream<TrustedPathsContainer> for TrustedPathsIo {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &TrustedPathsContainer,
    ) -> io::Result<()> {
        self.components.write(stream, value.as_slice())
    }

    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut TrustedPathsContainer,
    ) -> io::Result<bool> {
        self.components.read(stream, value.as_mut_slice())
    }
}
