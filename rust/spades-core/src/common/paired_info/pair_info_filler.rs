// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::sync::Mutex;

use crate::common::alignment::sequence_mapper_notifier::SequenceMapperListener;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::io::reads::paired_read::{PairedRead, PairedReadSeq};
use crate::common::math::xmath::gr;

use super::concurrent_pair_info_buffer::ConcurrentPairedInfoBuffer;
use super::index_point::{DeWeight, RawPoint};
use super::paired_info::UnclusteredPairedInfoIndex;
use super::paired_info_buffer::EdgePair;

pub type WeightF<'a> = dyn Fn(&EdgePair, &MappingRange, &MappingRange) -> f64 + Sync + 'a;

pub struct LatePairedIndexFiller<'g, 'i, F> {
    graph: &'g GraphCore<DeBruijnDataMaster>,
    weight: F,
    paired_index: Mutex<&'i mut UnclusteredPairedInfoIndex>,
    buffer: ConcurrentPairedInfoBuffer,
    round_distance: u32,
}

impl<'g, 'i, F> LatePairedIndexFiller<'g, 'i, F>
where
    F: Fn(&EdgePair, &MappingRange, &MappingRange) -> f64 + Sync,
{
    pub fn new(
        graph: &'g GraphCore<DeBruijnDataMaster>,
        weight: F,
        round_distance: u32,
        paired_index: &'i mut UnclusteredPairedInfoIndex,
    ) -> Self {
        Self {
            graph,
            weight,
            paired_index: Mutex::new(paired_index),
            buffer: ConcurrentPairedInfoBuffer::new(),
            round_distance,
        }
    }

    pub(super) fn process_paths(
        &self,
        first: impl IntoIterator<Item = (EdgeId, MappingRange)>,
        second: impl IntoIterator<Item = (EdgeId, MappingRange)> + Clone,
        read_distance: i32,
    ) {
        for (e1, m1) in first {
            for (e2, m2) in second.clone() {
                let weight = DeWeight::from((self.weight)(&(e1, e2), &m1, &m2));
                if !gr(f32::from(weight), 0.0) {
                    continue;
                }

                let kmer_distance = (read_distance as usize)
                    .wrapping_add(m2.initial_range.end_pos)
                    .wrapping_sub(m1.initial_range.start_pos);
                let mut edge_distance = (kmer_distance as i32)
                    .wrapping_add(m1.mapped_range.start_pos as i32)
                    .wrapping_sub(m2.mapped_range.end_pos as i32);
                if self.round_distance == u32::MAX {
                    edge_distance = self.graph.edge_length(e1) as i32;
                } else if self.round_distance > 1 {
                    edge_distance =
                        (f64::from(edge_distance) / f64::from(self.round_distance)).round() as i32;
                    edge_distance = edge_distance.wrapping_mul(self.round_distance as i32);
                }

                self.buffer
                    .add(self.graph, e1, e2, RawPoint::new(edge_distance, weight));
            }
        }
    }
}

impl<F> SequenceMapperListener for LatePairedIndexFiller<'_, '_, F>
where
    F: Fn(&EdgePair, &MappingRange, &MappingRange) -> f64 + Sync,
{
    fn start_process_library(&self, _: usize) {
        self.buffer.clear();
    }

    fn stop_process_library(&self) {
        let mut buffer = self.buffer.take();
        self.paired_index
            .lock()
            .expect("paired index")
            .move_assign(&mut buffer);
    }

    fn process_paired_read(
        &self,
        _: usize,
        read: &PairedRead,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_paths(first, second, read.distance());
    }

    fn process_paired_read_seq(
        &self,
        _: usize,
        read: &PairedReadSeq,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_paths(first, second, read.distance());
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.paired_index
            .lock()
            .expect("paired index")
            .bin_write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        self.paired_index
            .lock()
            .expect("paired index")
            .bin_read(self.graph, stream)
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let mut remote = UnclusteredPairedInfoIndex::new();
        remote.bin_read(self.graph, stream)?;
        self.paired_index
            .lock()
            .expect("paired index")
            .merge(self.graph, &remote);
        Ok(())
    }
}
