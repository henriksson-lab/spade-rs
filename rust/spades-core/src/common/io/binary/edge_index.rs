// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::alignment::edge_index::EdgeIndex;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

use super::io_base::{IoSingle, IoSingleCodec};
use super::{BinIStream, BinOStream};

pub struct EdgeIndexCodec {
    k: u32,
}

pub type EdgeIndexIo = IoSingle<EdgeIndexCodec>;

impl EdgeIndexIo {
    pub fn for_k(index_k: u32) -> Self {
        Self::new("edge index", ".kmidx", EdgeIndexCodec { k: index_k })
    }

    pub fn for_graph(graph: &PositionGraph) -> Self {
        Self::for_k(graph.master().k().wrapping_add(1))
    }
}

impl IoSingleCodec<EdgeIndex> for EdgeIndexCodec {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &EdgeIndex,
    ) -> io::Result<()> {
        stream.write(&self.k)?;
        value.bin_write(&mut stream.stream())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut EdgeIndex,
    ) -> io::Result<()> {
        let k = stream.read::<u32>()?;
        if k != self.k {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("edge index checkpoint has k={k}, expected {}", self.k),
            ));
        }
        value.clear();
        value.bin_read(&mut stream.stream())
    }
}
