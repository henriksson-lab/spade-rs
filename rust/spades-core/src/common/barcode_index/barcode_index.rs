// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeMap, BTreeSet},
    io::{self, Read, Write},
    sync::Mutex,
};

use crate::common::{
    assembly_graph::core::{
        debruijn_data::DeBruijnDataMaster,
        graph_core::{EdgeId, GraphCore},
    },
    io::binary::{bin_read, bin_write},
    sequence::range::Range,
};

type Graph = GraphCore<DeBruijnDataMaster>;
pub type BarcodeId = u64;

#[derive(Clone, Debug)]
pub struct FrameBarcodeInfo {
    count: usize,
    covered_bins: BTreeSet<usize>,
    leftmost_index: usize,
    rightmost_index: usize,
}

impl FrameBarcodeInfo {
    pub fn new(frames: usize) -> Self {
        Self {
            count: 0,
            covered_bins: BTreeSet::new(),
            leftmost_index: frames,
            rightmost_index: 0,
        }
    }

    pub fn update(&mut self, count: usize, left_frame: usize, right_frame: usize) {
        self.count += count;
        self.covered_bins.extend(left_frame..=right_frame);
        self.leftmost_index = self.leftmost_index.min(left_frame);
        self.rightmost_index = self.rightmost_index.max(right_frame);
    }

    pub fn merge(&mut self, other: &Self) {
        self.count += other.count;
        self.covered_bins.extend(&other.covered_bins);
        self.leftmost_index = self.leftmost_index.min(other.leftmost_index);
        self.rightmost_index = self.rightmost_index.max(other.rightmost_index);
    }

    pub fn get_count(&self) -> usize {
        self.count
    }
    pub fn get_leftmost(&self) -> usize {
        self.leftmost_index
    }
    pub fn get_rightmost(&self) -> usize {
        self.rightmost_index
    }
    pub fn get_covered(&self) -> usize {
        self.covered_bins.len()
    }

    fn bin_read(stream: &mut (impl Read + ?Sized)) -> io::Result<Self> {
        let count = bin_read(stream)?;
        let size: usize = bin_read(stream)?;
        let mut covered_bins = BTreeSet::new();
        for _ in 0..size {
            covered_bins.insert(bin_read(stream)?);
        }
        let leftmost_index = covered_bins.first().copied().unwrap_or(usize::MAX);
        let rightmost_index = covered_bins.last().copied().unwrap_or(0);
        Ok(Self {
            count,
            covered_bins,
            leftmost_index,
            rightmost_index,
        })
    }

    fn bin_write(&self, stream: &mut (impl Write + ?Sized)) -> io::Result<()> {
        bin_write(stream, &self.count)?;
        bin_write(stream, &self.covered_bins.len())?;
        for bin in &self.covered_bins {
            bin_write(stream, bin)?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct FrameEdgeEntry {
    edge_length: usize,
    frame_size: usize,
    number_of_frames: usize,
    pub(super) distribution: BTreeMap<BarcodeId, FrameBarcodeInfo>,
}

impl FrameEdgeEntry {
    pub fn new(edge_length: usize, frame_size: usize) -> Self {
        Self {
            edge_length,
            frame_size,
            number_of_frames: edge_length / frame_size + 1,
            distribution: BTreeMap::new(),
        }
    }

    pub fn get_frame_size(&self) -> usize {
        self.frame_size
    }
    pub fn get_number_of_frames(&self) -> usize {
        self.number_of_frames
    }
    pub fn distribution(&self) -> &BTreeMap<BarcodeId, FrameBarcodeInfo> {
        &self.distribution
    }

    pub fn filter(&mut self, trimming_threshold: usize, gap_threshold: usize) {
        self.distribution.retain(|_, info| {
            info.get_count() >= trimming_threshold
                && info.get_leftmost() <= gap_threshold / self.frame_size
        });
    }

    pub fn insert_barcode(&mut self, barcode: BarcodeId, count: usize, range: Range) {
        let left = range.start_pos / self.frame_size;
        let right = range.end_pos / self.frame_size;
        self.distribution
            .entry(barcode)
            .or_insert_with(|| FrameBarcodeInfo::new(self.number_of_frames))
            .update(count, left, right);
    }

    fn move_update(&mut self, other: Self) {
        self.distribution.extend(other.distribution);
    }

    fn bin_read(stream: &mut (impl Read + ?Sized)) -> io::Result<Self> {
        let edge_length = bin_read(stream)?;
        let frame_size = bin_read(stream)?;
        let number_of_frames = bin_read(stream)?;
        let size: usize = bin_read(stream)?;
        let mut distribution = BTreeMap::new();
        for _ in 0..size {
            let barcode = bin_read(stream)?;
            let info = FrameBarcodeInfo::bin_read(stream)?;
            distribution.entry(barcode).or_insert(info);
        }
        Ok(Self {
            edge_length,
            frame_size,
            number_of_frames,
            distribution,
        })
    }

    fn bin_write(&self, stream: &mut (impl Write + ?Sized)) -> io::Result<()> {
        bin_write(stream, &self.edge_length)?;
        bin_write(stream, &self.frame_size)?;
        bin_write(stream, &self.number_of_frames)?;
        bin_write(stream, &self.distribution.len())?;
        for (barcode, info) in &self.distribution {
            bin_write(stream, barcode)?;
            info.bin_write(stream)?;
        }
        Ok(())
    }
}

pub struct FrameConcurrentBarcodeIndexBuffer {
    entries: BTreeMap<EdgeId, Mutex<FrameEdgeEntry>>,
    frame_size: usize,
}

impl FrameConcurrentBarcodeIndexBuffer {
    pub fn new(graph: &Graph, frame_size: usize) -> Self {
        let entries = graph
            .edges()
            .map(|edge| {
                (
                    edge,
                    Mutex::new(FrameEdgeEntry::new(graph.edge_length(edge), frame_size)),
                )
            })
            .collect();
        Self {
            entries,
            frame_size,
        }
    }

    pub fn insert_barcode(&self, barcode: BarcodeId, edge: EdgeId, count: usize, range: Range) {
        self.entries[&edge]
            .lock()
            .expect("barcode buffer poisoned")
            .insert_barcode(barcode, count, range);
    }

    pub fn get_frame_size(&self) -> usize {
        self.frame_size
    }
}

pub struct FrameBarcodeIndex {
    frame_size: usize,
    pub(super) entries: BTreeMap<EdgeId, FrameEdgeEntry>,
}

impl FrameBarcodeIndex {
    pub fn new(frame_size: usize) -> Self {
        Self {
            frame_size,
            entries: BTreeMap::new(),
        }
    }

    pub fn size(&self) -> usize {
        self.entries.len()
    }
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
    pub fn get_frame_size(&self) -> usize {
        self.frame_size
    }
    pub fn set_frame_size(&mut self, frame_size: usize) {
        self.frame_size = frame_size;
    }
    pub fn get_entry(&self, edge: EdgeId) -> &FrameEdgeEntry {
        &self.entries[&edge]
    }

    pub fn iter(&self) -> impl Iterator<Item = (EdgeId, &FrameEdgeEntry)> {
        self.entries.iter().map(|(&edge, entry)| (edge, entry))
    }

    pub fn initial_fill_map(&mut self, graph: &Graph) {
        assert!(self.entries.is_empty());
        self.entries.extend(graph.edges().map(|edge| {
            (
                edge,
                FrameEdgeEntry::new(graph.edge_length(edge), self.frame_size),
            )
        }));
    }

    pub fn filter(&mut self, trimming_threshold: usize, gap_threshold: usize) {
        for entry in self.entries.values_mut() {
            entry.filter(trimming_threshold, gap_threshold);
        }
    }

    pub fn move_update(&mut self, buffer: FrameConcurrentBarcodeIndexBuffer) {
        for (edge, other) in buffer.entries {
            self.entries
                .get_mut(&edge)
                .expect("known edge")
                .move_update(other.into_inner().expect("barcode buffer poisoned"));
        }
    }

    pub fn bin_read(&mut self, stream: &mut (impl Read + ?Sized)) -> io::Result<()> {
        let size: usize = bin_read(stream)?;
        let mut entries = BTreeMap::new();
        for _ in 0..size {
            let edge = EdgeId::new(bin_read(stream)?);
            let entry = FrameEdgeEntry::bin_read(stream)?;
            entries.entry(edge).or_insert(entry);
        }
        self.entries = entries;
        Ok(())
    }

    pub fn bin_write(&self, stream: &mut (impl Write + ?Sized)) -> io::Result<()> {
        bin_write(stream, &self.entries.len())?;
        for (edge, entry) in self.iter() {
            bin_write(stream, &edge.int_id())?;
            entry.bin_write(stream)?;
        }
        Ok(())
    }
}
