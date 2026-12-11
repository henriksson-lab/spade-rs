// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::io::{self, Read, Write};
use std::sync::{Mutex, RwLock};

use crate::common::alignment::sequence_mapper_notifier::SequenceMapperListener;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::io::binary::Serializer;
use crate::common::io::reads::paired_read::{PairedRead, PairedReadSeq};

use super::insert_size_refiner::{HistType, find_mean, find_median};

#[derive(Default)]
struct CountData {
    total: usize,
    mapped: usize,
    negative: usize,
}

impl CountData {
    fn merge(&mut self, other: Self) {
        self.total = self.total.wrapping_add(other.total);
        self.mapped = self.mapped.wrapping_add(other.mapped);
        self.negative = self.negative.wrapping_add(other.negative);
    }

    fn bin_write(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.total.write(stream)?;
        self.mapped.write(stream)?;
        self.negative.write(stream)
    }

    fn bin_read(stream: &mut dyn Read) -> io::Result<Self> {
        Ok(Self {
            total: usize::read(stream)?,
            mapped: usize::read(stream)?,
            negative: usize::read(stream)?,
        })
    }
}

#[derive(Default)]
struct Lane {
    count: CountData,
    hist: HistType,
}

pub struct InsertSizeCounter<'g> {
    graph: &'g GraphCore<DeBruijnDataMaster>,
    edge_length_threshold: usize,
    ignore_negative: bool,
    state: Mutex<Lane>,
    lanes: RwLock<Vec<Mutex<Lane>>>,
}

impl<'g> InsertSizeCounter<'g> {
    pub fn new(
        graph: &'g GraphCore<DeBruijnDataMaster>,
        edge_length_threshold: usize,
        ignore_negative: bool,
    ) -> Self {
        Self {
            graph,
            edge_length_threshold,
            ignore_negative,
            state: Mutex::default(),
            lanes: RwLock::default(),
        }
    }

    pub fn hist(&self) -> HistType {
        self.state.lock().expect("insert-size count").hist.clone()
    }

    pub fn total(&self) -> usize {
        self.state.lock().expect("insert-size count").count.total
    }

    pub fn mapped(&self) -> usize {
        self.state.lock().expect("insert-size count").count.mapped
    }

    pub fn negative(&self) -> usize {
        self.state.lock().expect("insert-size count").count.negative
    }

    pub fn find_mean(&self, percentiles: &mut BTreeMap<usize, usize>) -> (f64, f64) {
        find_mean(
            &self.state.lock().expect("insert-size count").hist,
            percentiles,
        )
    }

    pub fn find_median(&self, cropped: &mut HistType) -> (f64, f64) {
        find_median(&self.state.lock().expect("insert-size count").hist, cropped)
    }

    fn process_paths(
        &self,
        thread: usize,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
        second_size: i32,
        insert_size_delta: i32,
    ) {
        let lanes = self.lanes.read().expect("insert-size lanes");
        let mut lane = lanes[thread].lock().expect("insert-size lane");
        lane.count.total = lane.count.total.wrapping_add(1);

        if first.size() != 1 || second.size() != 1 {
            return;
        }
        let (first_edge, first_mapping) = first.front().expect("one first-read mapping");
        let (second_edge, second_mapping) = second.front().expect("one second-read mapping");
        if first_edge != second_edge
            || self.graph.edge_length(first_edge) < self.edge_length_threshold
        {
            return;
        }

        let first_start = (first_mapping.mapped_range.start_pos as i32)
            .wrapping_sub(first_mapping.initial_range.start_pos as i32);
        let second_start = (second_mapping.mapped_range.start_pos as i32)
            .wrapping_sub(second_mapping.initial_range.start_pos as i32);
        let insert_size = second_start
            .wrapping_sub(first_start)
            .wrapping_add(second_size)
            .wrapping_add(insert_size_delta);
        if insert_size > 0 || self.ignore_negative {
            let count = lane.hist.entry(insert_size).or_default();
            *count = count.wrapping_add(1);
            lane.count.mapped = lane.count.mapped.wrapping_add(1);
        } else {
            lane.count.negative = lane.count.negative.wrapping_add(1);
        }
    }
}

impl SequenceMapperListener for InsertSizeCounter<'_> {
    fn start_process_library(&self, threads_count: usize) {
        let mut lanes = self.lanes.write().expect("insert-size lanes");
        *self.state.lock().expect("insert-size count") = Lane::default();
        *lanes = (0..threads_count).map(|_| Mutex::default()).collect();
    }

    fn stop_process_library(&self) {
        let mut lanes = self.lanes.write().expect("insert-size lanes");
        let mut state = self.state.lock().expect("insert-size count");
        for lane in lanes.drain(..) {
            state
                .count
                .merge(lane.into_inner().expect("insert-size lane").count);
        }
    }

    fn process_paired_read(
        &self,
        thread: usize,
        read: &PairedRead,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        let delta =
            i32::from(read.first().get_left_offset()) + i32::from(read.second().get_right_offset());
        self.process_paths(thread, first, second, read.second().size() as i32, delta);
    }

    fn process_paired_read_seq(
        &self,
        thread: usize,
        read: &PairedReadSeq,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        let delta =
            i32::from(read.first().get_left_offset()) + i32::from(read.second().get_right_offset());
        self.process_paths(thread, first, second, read.second().size() as i32, delta);
    }

    fn merge_buffer(&self, thread: usize) {
        let lanes = self.lanes.read().expect("insert-size lanes");
        let mut lane = lanes[thread].lock().expect("insert-size lane");
        let mut state = self.state.lock().expect("insert-size count");
        merge_hist(&mut state.hist, std::mem::take(&mut lane.hist));
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        let state = self.state.lock().expect("insert-size count");
        state.count.bin_write(stream)?;
        state.hist.write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        let count = CountData::bin_read(stream)?;
        let hist = HistType::read(stream)?;
        *self.state.lock().expect("insert-size count") = Lane { count, hist };
        Ok(())
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let count = CountData::bin_read(stream)?;
        let hist = HistType::read(stream)?;
        let mut state = self.state.lock().expect("insert-size count");
        state.count.merge(count);
        merge_hist(&mut state.hist, hist);
        Ok(())
    }
}

fn merge_hist(destination: &mut HistType, source: HistType) {
    for (size, count) in source {
        let total = destination.entry(size).or_default();
        *total = total.wrapping_add(count);
    }
}
