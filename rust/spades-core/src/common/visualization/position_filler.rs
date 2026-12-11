// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use crate::common::{
    alignment::sequence_mapper_fwd::SequenceMapper,
    assembly_graph::{
        core::graph::EdgeId, handlers::edges_position_handler::EdgesPositionHandler,
        paths::mapping_path::MappingPath,
    },
    io::reads::{
        file_read_flags::FileReadFlags,
        io_helper::{SingleStream, easy_stream},
        read_stream::ReadStream,
        single_read::SingleRead,
        wrapper_collection::PrefixAddingReaderWrapper,
    },
    pipeline::{graph_pack::GraphPack, sequence_mapper_gp_api::mapper_instance},
    sequence::sequence::Sequence,
};

pub struct PosFiller<'a, M> {
    mapper: M,
    edge_positions: &'a EdgesPositionHandler,
}

impl<'a, M: SequenceMapper> PosFiller<'a, M> {
    pub fn new(mapper: M, edge_positions: &'a EdgesPositionHandler) -> Self {
        Self {
            mapper,
            edge_positions,
        }
    }

    pub fn process_string(&self, sequence: &[u8], name: &[u8]) -> io::Result<MappingPath<EdgeId>> {
        let read = SingleRead::with_name(name.to_vec(), sequence.to_vec(), (0, 0), true)?;
        Ok(self.process(&read))
    }

    pub fn process_sequence(
        &self,
        sequence: &Sequence,
        name: &[u8],
    ) -> io::Result<MappingPath<EdgeId>> {
        self.process_string(sequence.str().as_bytes(), name)
    }

    pub fn process(&self, read: &SingleRead) -> MappingPath<EdgeId> {
        let path = self.mapper.map_read(read, false);
        for (edge, range) in &path {
            self.edge_positions
                .add_edge_position(edge, read.name(), range);
        }
        path
    }

    pub fn process_stream(&self, mut stream: SingleStream) -> io::Result<()> {
        let mut read = SingleRead::default();
        while !stream.eof() {
            stream.read(&mut read)?;
            self.process(&read);
        }
        Ok(())
    }
}

pub fn fill_pos_from_file(
    pack: &GraphPack,
    file: &Path,
    prefix: &[u8],
    with_rc: bool,
) -> io::Result<()> {
    let stream = easy_stream(file, with_rc, false, FileReadFlags::default())?;
    let stream = ReadStream::new(PrefixAddingReaderWrapper::new(stream, prefix));
    PosFiller::new(mapper_instance(pack), &pack.edge_positions).process_stream(stream)
}

pub fn fill_pos(pack: &GraphPack, sequence: &[u8], name: &[u8]) -> io::Result<()> {
    PosFiller::new(mapper_instance(pack), &pack.edge_positions).process_string(sequence, name)?;
    Ok(())
}
