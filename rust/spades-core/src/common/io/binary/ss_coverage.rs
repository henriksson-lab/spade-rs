// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::path::Path;

use crate::common::alignment::rna::ss_coverage::SsCoverageContainer;

use super::io_base::{IoBase, IoCollection, IoSingleDefault, IoStream, IoTraits};
use super::{BinIStream, BinOStream};

pub struct SsCoverageIo {
    components: IoCollection<IoSingleDefault>,
}

impl Default for SsCoverageIo {
    fn default() -> Self {
        Self {
            components: IoCollection::new(IoSingleDefault::from_serializer(
                "ss coverage",
                ".sscvr",
            )),
        }
    }
}

impl IoTraits for SsCoverageContainer {
    type Io = SsCoverageIo;
}

impl IoBase<SsCoverageContainer> for SsCoverageIo {
    fn save(&mut self, basename: &Path, value: &SsCoverageContainer) -> io::Result<()> {
        self.components.save(basename, value.as_slice())
    }

    fn load(&mut self, basename: &Path, value: &mut SsCoverageContainer) -> io::Result<bool> {
        self.components.load(basename, value.as_mut_slice())
    }
}

impl IoStream<SsCoverageContainer> for SsCoverageIo {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &SsCoverageContainer,
    ) -> io::Result<()> {
        self.components.write(stream, value.as_slice())
    }

    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut SsCoverageContainer,
    ) -> io::Result<bool> {
        self.components.read(stream, value.as_mut_slice())
    }
}
