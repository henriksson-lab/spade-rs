// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::assembly_graph::handlers::edges_position_handler::{
    EdgesPositionHandler, PositionTable,
};
use crate::common::assembly_graph::paths::mapping_path::MappingRange;
use crate::common::sequence::range::Range;

use super::io_base::{IoSingle, IoSingleCodec};
use super::{BinIStream, BinOStream, Serializer, bin_read, bin_write};

impl Serializer for Range {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.start_pos)?;
        bin_write(stream, &self.end_pos)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let start = bin_read(stream)?;
        let end = bin_read(stream)?;
        if end < start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "edge position range ends before it starts",
            ));
        }
        Ok(Self::new(start, end))
    }
}

pub struct EdgePositionsCodec<'g> {
    graph: &'g GraphCore<DeBruijnDataMaster>,
}

pub type EdgePositionsIo<'g> = IoSingle<EdgePositionsCodec<'g>>;

impl<'g> EdgePositionsIo<'g> {
    pub fn for_graph(graph: &'g GraphCore<DeBruijnDataMaster>) -> Self {
        Self::new("edge positions", ".pos", EdgePositionsCodec { graph })
    }
}

impl IoSingleCodec<EdgesPositionHandler> for EdgePositionsCodec<'_> {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        edge_pos: &EdgesPositionHandler,
    ) -> io::Result<()> {
        stream.write(&self.graph.e_size())?;
        let table = edge_pos.positions_view();
        for edge in self.graph.edges() {
            stream.write(&edge)?;
            if let Some(contigs) = table.get(&edge) {
                let count = contigs.values().map(|ranges| ranges.len()).sum::<usize>();
                stream.write(&count)?;
                for (contig, ranges) in contigs {
                    for range in ranges {
                        stream
                            .write(contig)?
                            .write(&range.initial_range)?
                            .write(&range.mapped_range)?;
                    }
                }
            } else {
                stream.write(&0usize)?;
            }
        }
        Ok(())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        edge_pos: &mut EdgesPositionHandler,
    ) -> io::Result<()> {
        let mut table = PositionTable::new();
        let edge_count = stream.read::<usize>()?;
        for _ in 0..edge_count {
            let edge = stream.read::<EdgeId>()?;
            let count = stream.read::<usize>()?;
            for _ in 0..count {
                let contig = stream.read::<Vec<u8>>()?;
                let initial_range = stream.read::<Range>()?;
                let mapped_range = stream.read::<Range>()?;
                edge_pos.add_to_table(
                    &mut table,
                    edge,
                    &contig,
                    MappingRange::new(initial_range, mapped_range),
                );
            }
        }
        edge_pos.replace_table(table);
        Ok(())
    }
}
