// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph_core::{DataMaster, GraphCore};
use crate::common::paired_info::index_point::IndexPointTraits;
use crate::common::paired_info::paired_info::{PairedIndex, PairedIndices};

use super::io_base::{IoBase, IoCollection, IoSingle, IoSingleCodec, IoStream};
use super::{BinIStream, BinOStream};

pub struct PairedIndexCodec<'g, M: DataMaster> {
    graph: &'g GraphCore<M>,
}

pub type PairedIndexIo<'g, M> = IoSingle<PairedIndexCodec<'g, M>>;

impl<'g, M: DataMaster> PairedIndexIo<'g, M> {
    pub fn for_graph(graph: &'g GraphCore<M>) -> Self {
        Self::new("paired index", ".prd", PairedIndexCodec { graph })
    }
}

impl<M: DataMaster, T: IndexPointTraits> IoSingleCodec<PairedIndex<T>> for PairedIndexCodec<'_, M> {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        index: &PairedIndex<T>,
    ) -> io::Result<()> {
        index.bin_write(stream.stream())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        index: &mut PairedIndex<T>,
    ) -> io::Result<()> {
        index.bin_read(self.graph, stream.stream())
    }
}

pub struct PairedIndicesIo<'g, M: DataMaster> {
    components: IoCollection<PairedIndexIo<'g, M>>,
}

impl<'g, M: DataMaster> PairedIndicesIo<'g, M> {
    pub fn for_graph(graph: &'g GraphCore<M>) -> Self {
        Self {
            components: IoCollection::new(PairedIndexIo::for_graph(graph)),
        }
    }

    pub fn bin_write<T: IndexPointTraits, W: Write + ?Sized>(
        &mut self,
        stream: &mut W,
        indices: &PairedIndices<T>,
    ) -> io::Result<()> {
        self.write(&mut BinOStream::new(stream), indices)
    }

    pub fn bin_read<T: IndexPointTraits, R: Read + ?Sized>(
        &mut self,
        stream: &mut R,
        indices: &mut PairedIndices<T>,
    ) -> io::Result<bool> {
        self.read(&mut BinIStream::new(stream), indices)
    }
}

impl<M: DataMaster, T: IndexPointTraits> IoBase<PairedIndices<T>> for PairedIndicesIo<'_, M> {
    fn save(&mut self, basename: &Path, indices: &PairedIndices<T>) -> io::Result<()> {
        self.components.save(basename, indices.as_slice())
    }

    fn load(&mut self, basename: &Path, indices: &mut PairedIndices<T>) -> io::Result<bool> {
        self.components.load(basename, indices.as_mut_slice())
    }
}

impl<M: DataMaster, T: IndexPointTraits> IoStream<PairedIndices<T>> for PairedIndicesIo<'_, M> {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        indices: &PairedIndices<T>,
    ) -> io::Result<()> {
        self.components.write(stream, indices.as_slice())
    }

    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        indices: &mut PairedIndices<T>,
    ) -> io::Result<bool> {
        self.components.read(stream, indices.as_mut_slice())
    }
}
