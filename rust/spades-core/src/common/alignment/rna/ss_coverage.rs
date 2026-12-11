// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, btree_map};
use std::io::{self, BufRead, Read, Write};
use std::ops::{Index, IndexMut};

use crate::common::assembly_graph::core::{
    coverage::CoverageIndex,
    graph::{EdgeId, Graph},
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::io::binary::access::BinArchiveSaveLoad;
use crate::common::io::binary::{Serializer, StreamArchiveReader, StreamArchiveWriter};
use crate::common::math::xmath as math;
use crate::common::sequence::range::Range;

pub type InnerMap = BTreeMap<EdgeId, f64>;

#[derive(Clone, Default)]
pub struct SsCoverageStorage {
    storage: InnerMap,
}

impl SsCoverageStorage {
    pub fn new() -> Self {
        Self::default()
    }

    fn set_coverage(&mut self, edge: EdgeId, value: f64) {
        self.storage.insert(edge, value);
    }

    pub fn get_coverage(&self, graph: &PositionGraph, edge: EdgeId, reverse: bool) -> f64 {
        let edge = if reverse {
            graph.conjugate_edge(edge)
        } else {
            edge
        };
        self.storage.get(&edge).copied().unwrap_or_default()
    }

    pub fn increase_kmer_count(
        &mut self,
        graph: &PositionGraph,
        edge: EdgeId,
        count: usize,
        add_reverse: bool,
    ) {
        *self.storage.entry(edge).or_default() += count as f64;
        if add_reverse {
            *self.storage.entry(graph.conjugate_edge(edge)).or_default() += count as f64;
        }
    }

    pub fn clear(&mut self) {
        self.storage.clear();
    }

    pub fn recalculate_coverage(&mut self, graph: &PositionGraph) {
        for (&edge, coverage) in &mut self.storage {
            *coverage /= graph.edge_length(edge) as f64;
        }
    }

    pub fn iter(&self) -> btree_map::Iter<'_, EdgeId, f64> {
        self.storage.iter()
    }

    pub fn save<W: Write + ?Sized>(
        &self,
        graph: &PositionGraph,
        edge: EdgeId,
        output: &mut W,
    ) -> io::Result<()> {
        write!(output, "{}", self.get_coverage(graph, edge, false))
    }

    pub fn load<R: BufRead + ?Sized>(&mut self, edge: EdgeId, input: &mut R) -> io::Result<()> {
        let coverage = read_coverage(input)?;
        self.set_coverage(edge, coverage);
        Ok(())
    }
}

impl BinArchiveSaveLoad for SsCoverageStorage {
    fn bin_archive_save<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        archive.write(&self.storage.len())?;
        for (edge, value) in &self.storage {
            archive.write(edge)?;
            archive.write(value)?;
        }
        Ok(())
    }

    fn bin_archive_load<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        let mut loaded = Self::new();
        let count = archive.get::<usize>()?;
        for _ in 0..count {
            let edge = archive.get::<EdgeId>()?;
            let value = archive.get::<f64>()?;
            loaded.set_coverage(edge, value);
        }
        *self = loaded;
        Ok(())
    }
}

impl Serializer for SsCoverageStorage {
    fn write<W: Write + ?Sized>(&self, output: &mut W) -> io::Result<()> {
        self.bin_archive_save(&mut StreamArchiveWriter::new(output))
    }

    fn read<R: Read + ?Sized>(input: &mut R) -> io::Result<Self> {
        let mut loaded = Self::new();
        loaded.bin_archive_load(&mut StreamArchiveReader::new(input))?;
        Ok(loaded)
    }

    fn read_into<R: Read + ?Sized>(&mut self, input: &mut R) -> io::Result<()> {
        self.bin_archive_load(&mut StreamArchiveReader::new(input))
    }
}

fn read_coverage<R: BufRead + ?Sized>(input: &mut R) -> io::Result<f64> {
    let mut token = Vec::new();
    loop {
        let available = input.fill_buf()?;
        if available.is_empty() {
            break;
        }
        let start = if token.is_empty() {
            available
                .iter()
                .take_while(|byte| byte.is_ascii_whitespace())
                .count()
        } else {
            0
        };
        let len = available[start..]
            .iter()
            .take_while(|byte| !byte.is_ascii_whitespace())
            .count();
        let end = start + len;
        token.extend_from_slice(&available[start..end]);
        let boundary = end < available.len();
        input.consume(end);
        if boundary {
            break;
        }
    }
    std::str::from_utf8(&token)
        .ok()
        .and_then(|token| token.parse::<f64>().ok())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid strand-specific coverage value",
            )
        })
}

#[derive(Default)]
pub struct SsCoverageContainer {
    data: Vec<SsCoverageStorage>,
}

impl SsCoverageContainer {
    pub fn new(count: usize) -> Self {
        Self {
            data: vec![SsCoverageStorage::new(); count],
        }
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn clear(&mut self) {
        for storage in &mut self.data {
            storage.clear();
        }
    }

    pub fn as_slice(&self) -> &[SsCoverageStorage] {
        &self.data
    }

    pub fn as_mut_slice(&mut self) -> &mut [SsCoverageStorage] {
        &mut self.data
    }
}

impl Index<usize> for SsCoverageContainer {
    type Output = SsCoverageStorage;

    fn index(&self, index: usize) -> &Self::Output {
        &self.data[index]
    }
}

impl IndexMut<usize> for SsCoverageContainer {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.data[index]
    }
}

pub type EdgeBucket = Vec<usize>;
pub type InnerSplitMap = BTreeMap<EdgeId, EdgeBucket>;

#[derive(Clone)]
pub struct SsCoverageSplitter {
    bin_size: usize,
    min_edge_len: usize,
    min_edge_coverage: f64,
    coverage_margin: f64,
    min_flanking_coverage: f64,
    storage: InnerSplitMap,
    first_bin_size: BTreeMap<EdgeId, usize>,
}

impl SsCoverageSplitter {
    fn is_coverage_different(&self, first: f64, second: f64) -> bool {
        if math::eq(second, 0.0) && math::eq(first, 0.0) {
            return false;
        }
        if math::gr(first, second) {
            math::ge(first, self.min_flanking_coverage)
                && math::ge(first, second * self.coverage_margin)
        } else {
            math::ge(second, self.min_flanking_coverage)
                && math::ge(second, first * self.coverage_margin)
        }
    }

    fn detect_edge_split(&self, graph: &PositionGraph, edge: EdgeId, bins: &[usize]) -> usize {
        assert!(bins.len() >= 3);
        let conjugate_bins = &self.storage[&graph.conjugate_edge(edge)];
        assert_eq!(bins.len(), conjugate_bins.len());

        if !self.check_coverage_condition(bins, conjugate_bins) {
            return 0;
        }
        let descending = self.is_coverage_descending(bins);
        let Some(index) = (0..bins.len())
            .find(|&index| self.has_coverage_intersected(descending, index, bins, conjugate_bins))
        else {
            return 0;
        };

        let pos = index * self.bin_size;
        debug_assert!(pos < graph.edge_length(edge));
        pos
    }

    fn is_coverage_descending(&self, bins: &[usize]) -> bool {
        let last_whole_bin = bins.len() - 2;
        let front = bins[0] as f64 / self.bin_size as f64;
        let back = bins[last_whole_bin] as f64 / self.bin_size as f64;
        math::gr(front, back)
    }

    fn check_coverage_condition(&self, bins: &[usize], conjugate_bins: &[usize]) -> bool {
        let last_whole_bin = bins.len() - 2;
        let fwd_front = bins[0] as f64 / self.bin_size as f64;
        let fwd_back = bins[last_whole_bin] as f64 / self.bin_size as f64;
        let rev_front = conjugate_bins[1] as f64 / self.bin_size as f64;
        let rev_back = conjugate_bins[conjugate_bins.len() - 1] as f64 / self.bin_size as f64;

        if !self.is_coverage_different(fwd_front, fwd_back)
            || !self.is_coverage_different(rev_front, rev_back)
            || !self.is_coverage_different(fwd_front, rev_back)
            || !self.is_coverage_different(rev_front, fwd_back)
        {
            return false;
        }
        if self.is_coverage_descending(bins) {
            !math::ls(fwd_front, rev_back) && !math::ls(rev_front, fwd_back)
        } else {
            !math::gr(fwd_front, rev_back) && !math::gr(rev_front, fwd_back)
        }
    }

    fn has_coverage_intersected(
        &self,
        descending: bool,
        index: usize,
        bins: &[usize],
        conjugate_bins: &[usize],
    ) -> bool {
        let opposite = conjugate_bins[bins.len() - 1 - index];
        if descending {
            bins[index] < opposite
        } else {
            bins[index] > opposite
        }
    }

    fn is_edge_valid(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        edge != graph.conjugate_edge(edge)
            && graph.edge_length(edge) >= self.min_edge_len
            && math::ge(CoverageIndex.coverage(graph, edge), self.min_edge_coverage)
    }

    pub fn new(
        graph: &PositionGraph,
        bin_size: usize,
        min_edge_len: usize,
        min_edge_coverage: f64,
        coverage_margin: f64,
        min_flanking_coverage: f64,
    ) -> Self {
        assert!(bin_size > 0 && min_edge_len >= bin_size.saturating_mul(3));
        let mut splitter = Self {
            bin_size,
            min_edge_len,
            min_edge_coverage,
            coverage_margin,
            min_flanking_coverage,
            storage: BTreeMap::new(),
            first_bin_size: BTreeMap::new(),
        };
        splitter.init(graph);
        splitter
    }

    pub fn bin_size(&self) -> usize {
        self.bin_size
    }
    pub fn min_edge_len(&self) -> usize {
        self.min_edge_len
    }
    pub fn min_edge_coverage(&self) -> f64 {
        self.min_edge_coverage
    }
    pub fn coverage_margin(&self) -> f64 {
        self.coverage_margin
    }
    pub fn min_flanking_coverage(&self) -> f64 {
        self.min_flanking_coverage
    }

    pub fn init(&mut self, graph: &PositionGraph) {
        self.storage.clear();
        self.first_bin_size.clear();
        for edge in graph.edges() {
            if !self.is_edge_valid(graph, edge) {
                continue;
            }
            let length = graph.edge_length(edge);
            self.storage
                .insert(edge, vec![0; length / self.bin_size + 1]);
            let first = if edge < graph.conjugate_edge(edge) {
                self.bin_size
            } else {
                length % self.bin_size
            };
            self.first_bin_size.insert(edge, first);
        }
    }

    pub fn increase_kmer_count(
        &mut self,
        graph: &PositionGraph,
        edge: EdgeId,
        mapped_range: Range,
    ) {
        if mapped_range.empty() || !self.is_edge_valid(graph, edge) {
            return;
        }

        let first = self.first_bin_size[&edge] as i32;
        let left = (mapped_range.start_pos as i32).wrapping_sub(first);
        let right = (mapped_range.end_pos as i32).wrapping_sub(first);
        let left_bin = if left < 0 {
            0
        } else {
            left as usize / self.bin_size + 1
        };
        let right_bin = if right < 0 {
            0
        } else {
            right as usize / self.bin_size + 1
        };
        let bins = self
            .storage
            .get_mut(&edge)
            .expect("edge coverage splitter initialized for graph");

        if left_bin == right_bin {
            bins[left_bin] = bins[left_bin].wrapping_add(mapped_range.size());
        } else {
            let left_kmers = if left < 0 {
                left.unsigned_abs() as usize
            } else {
                self.bin_size - left as usize % self.bin_size
            };
            let right_kmers = right as usize % self.bin_size;
            bins[left_bin] = bins[left_bin].wrapping_add(left_kmers);
            // An exclusive endpoint can land just past the final reverse-strand bin.
            if right_kmers != 0 {
                bins[right_bin] = bins[right_bin].wrapping_add(right_kmers);
            }
            for bin in &mut bins[left_bin + 1..right_bin] {
                *bin = bin.wrapping_add(self.bin_size);
            }
        }
    }

    pub fn clear(&mut self) {
        for bins in self.storage.values_mut() {
            bins.fill(0);
        }
    }

    pub fn merge_other(&mut self, other: &Self) {
        assert_eq!(self.bin_size, other.bin_size);
        assert_eq!(self.min_edge_len, other.min_edge_len);
        assert_eq!(self.min_edge_coverage, other.min_edge_coverage);

        for (edge, bins) in &other.storage {
            let target = self
                .storage
                .get_mut(edge)
                .expect("splitters refer to the same graph");
            assert_eq!(target.len(), bins.len());
            for (target, &count) in target.iter_mut().zip(bins) {
                *target = target.wrapping_add(count);
            }
        }
    }

    pub fn split_edges(&self, graph: &mut Graph) -> usize {
        let mut splits = Vec::new();
        for (&edge, bins) in &self.storage {
            if edge < graph.conjugate_edge(edge) {
                continue;
            }
            let pos = self.detect_edge_split(graph, edge, bins);
            if pos != 0 {
                splits.push((edge, pos));
            }
        }

        for &(edge, pos) in &splits {
            graph.split_edge(edge, pos);
        }
        splits.len()
    }
}
