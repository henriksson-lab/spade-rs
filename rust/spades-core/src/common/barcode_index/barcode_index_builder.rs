// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    io,
    sync::Mutex,
};

use crate::common::{
    alignment::sequence_mapper_fwd::SequenceMapper,
    assembly_graph::{
        core::{
            debruijn_data::DeBruijnDataMaster,
            graph_core::{EdgeId, GraphCore},
        },
        paths::mapping_path::MappingPath,
    },
    io::reads::{
        io_helper::{PairedStreams, TellSeqStreams},
        paired_read::PairedRead,
        read_processor::ReadProcessor,
        read_stream::{ReadStream, ReadStreamSource},
        read_stream_vector::ReadStreamList,
    },
    sequence::nucl::is_nucl,
};

use super::barcode_index::{BarcodeId, FrameBarcodeIndex, FrameConcurrentBarcodeIndexBuffer};

type Graph = GraphCore<DeBruijnDataMaster>;

struct BarcodeEncoder {
    data: Mutex<BarcodeMap>,
}

struct BarcodeMap {
    ids: HashMap<Vec<u8>, BarcodeId>,
    next_id: BarcodeId,
}

impl BarcodeEncoder {
    fn new(start: BarcodeId) -> Self {
        Self {
            data: Mutex::new(BarcodeMap {
                ids: HashMap::new(),
                next_id: start,
            }),
        }
    }

    fn find_or_insert(&self, barcode: &[u8]) -> BarcodeId {
        let mut map = self.data.lock().expect("barcode map poisoned");
        if let Some(&known) = map.ids.get(barcode) {
            return known;
        }
        let id = map.next_id;
        map.next_id += 1;
        map.ids.insert(barcode.to_vec(), id);
        id
    }

    fn size(&self) -> BarcodeId {
        self.data.lock().expect("barcode map poisoned").next_id
    }
}

struct ConcurrentBufferFiller<'a> {
    graph: &'a Graph,
    buffer: &'a FrameConcurrentBarcodeIndexBuffer,
    mapper: &'a dyn SequenceMapper,
    barcode_prefixes: &'a [&'a [u8]],
    encoder: BarcodeEncoder,
}

impl<'a> ConcurrentBufferFiller<'a> {
    fn new(
        graph: &'a Graph,
        buffer: &'a FrameConcurrentBarcodeIndexBuffer,
        mapper: &'a dyn SequenceMapper,
        barcode_prefixes: &'a [&'a [u8]],
        starting_barcode: BarcodeId,
    ) -> Self {
        Self {
            graph,
            buffer,
            mapper,
            barcode_prefixes,
            encoder: BarcodeEncoder::new(starting_barcode),
        }
    }

    fn process_pair(&self, pair: &PairedRead, auxiliary: Option<&[u8]>) {
        let left = self
            .mapper
            .map_sequence(&pair.first().sequence(false), false);
        let right = self
            .mapper
            .map_sequence(&pair.second().sequence(false), false);
        let barcode = if let Some(auxiliary) = auxiliary {
            auxiliary
        } else {
            let left = ten_x_barcode_from_read(pair.first().comment(), self.barcode_prefixes);
            let right = ten_x_barcode_from_read(pair.second().comment(), self.barcode_prefixes);
            if left != right {
                return;
            }
            left
        };
        if !barcode.is_empty() {
            self.process_paired_read(barcode, &left, &right);
        }
    }

    fn process_paired_read(
        &self,
        barcode: &[u8],
        left: &MappingPath<EdgeId>,
        right: &MappingPath<EdgeId>,
    ) {
        let id = self.encoder.find_or_insert(barcode);
        self.insert_mapping_path(id, left);
        self.insert_mapping_path(id, right);
    }

    fn insert_mapping_path(&self, barcode: BarcodeId, path: &MappingPath<EdgeId>) {
        for (edge, mapping) in path.iter() {
            let range = mapping.mapped_range;
            self.buffer.insert_barcode(barcode, edge, 1, range);
            self.buffer.insert_barcode(
                barcode,
                self.graph.conjugate_edge(edge),
                1,
                range.invert(self.graph.edge_length(edge)),
            );
        }
    }
}

fn ten_x_barcode_from_read<'a>(comment: &'a [u8], prefixes: &[&[u8]]) -> &'a [u8] {
    for &prefix in prefixes {
        if let Some(start) = comment
            .windows(prefix.len())
            .position(|window| window == prefix)
        {
            let value = &comment[start + prefix.len()..];
            let end = value
                .iter()
                .position(|&base| !is_nucl(base))
                .unwrap_or(value.len());
            return &value[..end];
        }
    }
    &[]
}

pub struct FrameBarcodeIndexBuilder<'a> {
    graph: &'a Graph,
    mapper: &'a dyn SequenceMapper,
    barcode_prefixes: &'a [&'a [u8]],
    frame_size: usize,
    threads: usize,
}

impl<'a> FrameBarcodeIndexBuilder<'a> {
    pub fn new(
        graph: &'a Graph,
        mapper: &'a dyn SequenceMapper,
        barcode_prefixes: &'a [&'a [u8]],
        frame_size: usize,
        threads: usize,
    ) -> Self {
        Self {
            graph,
            mapper,
            barcode_prefixes,
            frame_size,
            threads,
        }
    }

    pub fn construct_paired_index(
        &self,
        streams: PairedStreams,
        index: &mut FrameBarcodeIndex,
    ) -> io::Result<()> {
        self.construct_barcode_index(streams, index, |filler, pair| {
            filler.process_pair(&pair, None)
        })
    }

    pub fn construct_tell_seq_index(
        &self,
        streams: TellSeqStreams,
        index: &mut FrameBarcodeIndex,
    ) -> io::Result<()> {
        self.construct_barcode_index(streams, index, |filler, pair| {
            let barcode = pair.aux().sequence(false).str();
            filler.process_pair(&pair, Some(barcode.as_bytes()));
        })
    }

    fn construct_barcode_index<R: Default + Send>(
        &self,
        mut streams: ReadStreamList<'_, R>,
        index: &mut FrameBarcodeIndex,
        process: impl Fn(&ConcurrentBufferFiller<'_>, R) + Sync,
    ) -> io::Result<()> {
        let mut starting_barcode = 0;
        index.set_frame_size(self.frame_size);
        index.initial_fill_map(self.graph);
        for stream in streams.iter_mut() {
            let buffer = FrameConcurrentBarcodeIndexBuffer::new(self.graph, self.frame_size);
            let filler = ConcurrentBufferFiller::new(
                self.graph,
                &buffer,
                self.mapper,
                self.barcode_prefixes,
                starting_barcode,
            );
            ReadProcessor::new(self.threads).run(&mut StreamRef(stream), |read| {
                process(&filler, read);
                false
            })?;
            starting_barcode += filler.encoder.size();
            index.move_update(buffer);
        }
        eprintln!("{starting_barcode} total barcodes in the barcode index");
        Ok(())
    }
}

pub fn downsample_barcode_index(
    graph: &Graph,
    original: &FrameBarcodeIndex,
    fraction: f64,
    seed: i32,
) -> FrameBarcodeIndex {
    let barcodes: BTreeSet<_> = original
        .iter()
        .flat_map(|(_, entry)| entry.distribution().keys().copied())
        .collect();
    eprintln!("Number of encountered barcodes: {}", barcodes.len());
    let mut remaining = barcodes.len();
    let mut target = (remaining as f64 * fraction).round() as usize;
    let mut rng = Mt19937::new(seed as u32);
    let mut passed = BTreeSet::new();
    for barcode in barcodes {
        if rng.below(remaining) < target {
            passed.insert(barcode);
            target -= 1;
        }
        remaining -= 1;
    }
    eprintln!("Passed barcodes: {}", passed.len());

    let mut result = FrameBarcodeIndex::new(original.get_frame_size());
    result.initial_fill_map(graph);
    for (edge, entry) in original.iter() {
        let updated: BTreeMap<_, _> = entry
            .distribution()
            .iter()
            .filter(|(barcode, _)| passed.contains(barcode))
            .map(|(&barcode, info)| (barcode, info.clone()))
            .collect();
        result
            .entries
            .get_mut(&edge)
            .expect("known edge")
            .distribution = updated;
    }
    result
}

struct Mt19937 {
    state: [u32; 624],
    index: usize,
}

impl Mt19937 {
    fn new(seed: u32) -> Self {
        let mut state = [0; 624];
        state[0] = seed;
        for i in 1..state.len() {
            let previous = state[i - 1];
            state[i] = 1812433253u32
                .wrapping_mul(previous ^ (previous >> 30))
                .wrapping_add(i as u32);
        }
        Self { state, index: 624 }
    }

    fn next(&mut self) -> u32 {
        if self.index == self.state.len() {
            for i in 0..self.state.len() {
                let mixed = (self.state[i] & 0x80000000) | (self.state[(i + 1) % 624] & 0x7fffffff);
                self.state[i] =
                    self.state[(i + 397) % 624] ^ (mixed >> 1) ^ (0x9908b0df * (mixed & 1));
            }
            self.index = 0;
        }
        let mut value = self.state[self.index];
        self.index += 1;
        value ^= value >> 11;
        value ^= (value << 7) & 0x9d2c5680;
        value ^= (value << 15) & 0xefc60000;
        value ^ (value >> 18)
    }

    fn below(&mut self, bound: usize) -> usize {
        let bound = bound as u64;
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let draw = (u64::from(self.next()) << 32) | u64::from(self.next());
            if draw >= threshold {
                return (draw % bound) as usize;
            }
        }
    }
}

struct StreamRef<'r, 's, T>(&'r mut ReadStream<'s, T>);

impl<T> ReadStreamSource<T> for StreamRef<'_, '_, T> {
    fn is_open(&self) -> bool {
        self.0.is_open()
    }
    fn eof(&mut self) -> bool {
        self.0.eof()
    }
    fn read(&mut self, value: &mut T) -> io::Result<()> {
        self.0.read(value).map(|_| ())
    }
    fn close(&mut self) -> io::Result<()> {
        self.0.close()
    }
    fn reset(&mut self) -> io::Result<()> {
        self.0.reset()
    }
}
