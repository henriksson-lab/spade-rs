// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    io::{self, Read, Write},
    sync::{Mutex, RwLock},
};

use crate::common::{
    alignment::sequence_mapper_notifier::SequenceMapperListener,
    assembly_graph::{
        core::graph::EdgeId, index::edge_position_index::PositionGraph,
        paths::mapping_path::MappingPath,
    },
    io::{
        binary::Serializer,
        reads::single_read::{SingleRead, SingleReadSeq},
    },
};

use super::ss_coverage::{SsCoverageSplitter, SsCoverageStorage};

pub struct SsCoverageFiller<'a> {
    graph: &'a PositionGraph,
    storage: Mutex<&'a mut SsCoverageStorage>,
    temporary: RwLock<Vec<Mutex<SsCoverageStorage>>>,
    symmetric: bool,
}

impl<'a> SsCoverageFiller<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        storage: &'a mut SsCoverageStorage,
        symmetric: bool,
    ) -> Self {
        Self {
            graph,
            storage: Mutex::new(storage),
            temporary: RwLock::default(),
            symmetric,
        }
    }

    fn process_range(&self, thread_index: usize, path: &MappingPath<EdgeId>) {
        let buffers = self.temporary.read().expect("coverage buffers");
        let mut storage = buffers[thread_index].lock().expect("coverage buffer");
        for (edge, range) in path {
            storage.increase_kmer_count(
                self.graph,
                edge,
                range.mapped_range.size(),
                self.symmetric,
            );
        }
    }
}

impl SequenceMapperListener for SsCoverageFiller<'_> {
    fn start_process_library(&self, threads_count: usize) {
        let mut buffers = self.temporary.write().expect("coverage buffers");
        *buffers = (0..threads_count)
            .map(|_| Mutex::new(SsCoverageStorage::new()))
            .collect();
    }

    fn stop_process_library(&self) {
        self.temporary.write().expect("coverage buffers").clear();
        self.storage
            .lock()
            .expect("coverage storage")
            .recalculate_coverage(self.graph);
    }

    fn process_single_read(&self, thread_index: usize, _: &SingleRead, path: &MappingPath<EdgeId>) {
        self.process_range(thread_index, path);
    }

    fn process_single_read_seq(
        &self,
        thread_index: usize,
        _: &SingleReadSeq,
        path: &MappingPath<EdgeId>,
    ) {
        self.process_range(thread_index, path);
    }

    fn merge_buffer(&self, thread_index: usize) {
        let buffers = self.temporary.read().expect("coverage buffers");
        let mut buffer = buffers[thread_index].lock().expect("coverage buffer");
        let mut storage = self.storage.lock().expect("coverage storage");
        for (&edge, &count) in buffer.iter() {
            storage.increase_kmer_count(self.graph, edge, count as usize, false);
        }
        buffer.clear();
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.storage.lock().expect("coverage storage").write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        self.storage
            .lock()
            .expect("coverage storage")
            .read_into(stream)
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let remote = SsCoverageStorage::read(stream)?;
        let mut storage = self.storage.lock().expect("coverage storage");
        for (&edge, &count) in remote.iter() {
            storage.increase_kmer_count(self.graph, edge, count as usize, false);
        }
        Ok(())
    }
}

pub struct SsBinCoverageFiller<'a> {
    graph: &'a PositionGraph,
    storage: Mutex<&'a mut SsCoverageSplitter>,
    temporary: RwLock<Vec<Mutex<SsCoverageSplitter>>>,
}

impl<'a> SsBinCoverageFiller<'a> {
    pub fn new(graph: &'a PositionGraph, storage: &'a mut SsCoverageSplitter) -> Self {
        Self {
            graph,
            storage: Mutex::new(storage),
            temporary: RwLock::default(),
        }
    }

    fn process_range(&self, thread_index: usize, path: &MappingPath<EdgeId>) {
        let buffers = self.temporary.read().expect("bin coverage buffers");
        let mut storage = buffers[thread_index].lock().expect("bin coverage buffer");
        for (edge, range) in path {
            storage.increase_kmer_count(self.graph, edge, range.mapped_range);
        }
    }
}

impl SequenceMapperListener for SsBinCoverageFiller<'_> {
    fn start_process_library(&self, threads_count: usize) {
        let mut buffers = self.temporary.write().expect("bin coverage buffers");
        let storage = self.storage.lock().expect("bin coverage storage");
        *buffers = (0..threads_count)
            .map(|_| {
                Mutex::new(SsCoverageSplitter::new(
                    self.graph,
                    storage.bin_size(),
                    storage.min_edge_len(),
                    storage.min_edge_coverage(),
                    storage.coverage_margin(),
                    storage.min_flanking_coverage(),
                ))
            })
            .collect();
    }

    fn stop_process_library(&self) {
        self.temporary
            .write()
            .expect("bin coverage buffers")
            .clear();
    }

    fn process_single_read(&self, thread_index: usize, _: &SingleRead, path: &MappingPath<EdgeId>) {
        self.process_range(thread_index, path);
    }

    fn process_single_read_seq(
        &self,
        thread_index: usize,
        _: &SingleReadSeq,
        path: &MappingPath<EdgeId>,
    ) {
        self.process_range(thread_index, path);
    }

    fn merge_buffer(&self, thread_index: usize) {
        let buffers = self.temporary.read().expect("bin coverage buffers");
        let mut buffer = buffers[thread_index].lock().expect("bin coverage buffer");
        self.storage
            .lock()
            .expect("bin coverage storage")
            .merge_other(&buffer);
        buffer.clear();
    }
}
