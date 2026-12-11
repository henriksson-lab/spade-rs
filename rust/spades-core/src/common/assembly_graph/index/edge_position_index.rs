// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;
use std::io::{self, Read, Seek, Write};
use std::path::Path;

use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::io::binary::{NativeValue, Serializer};
use crate::common::kmer_index::kmer_mph::boophf::Boophf;
use crate::common::kmer_index::kmer_mph::kmer_index::KmerIndex;
use crate::common::kmer_index::ph_map::kmer_maps::KeyStoringMap;
use crate::common::kmer_index::ph_map::perfect_hash_map::{InvertableMapKey, PerfectHashMap};
use crate::common::kmer_index::ph_map::storing_traits::InvertableStoring;
use crate::common::sequence::rtseq::RtSeq;

pub type PositionGraph = GraphCore<DeBruijnDataMaster>;
pub type PositionKey<'a> = InvertableMapKey<'a, RtSeq>;

const LOCK_BIT: u32 = 1 << 31;
const CLEARED: u32 = u32::MAX & !LOCK_BIT;
const TOMBSTONE: u32 = (u32::MAX - 1) & !LOCK_BIT;

pub trait EdgeIdHolder: Copy + Default + Serializer + Send + Sync + 'static {
    fn from_edge_id(edge: EdgeId) -> Self;
    fn into_edge_id(self) -> EdgeId;
}

impl EdgeIdHolder for EdgeId {
    fn from_edge_id(edge: EdgeId) -> Self {
        edge
    }

    fn into_edge_id(self) -> EdgeId {
        self
    }
}

impl EdgeIdHolder for u32 {
    fn from_edge_id(edge: EdgeId) -> Self {
        Self::try_from(edge.int_id()).expect("edge ID exceeds compact position index")
    }

    fn into_edge_id(self) -> EdgeId {
        EdgeId::new(u64::from(self))
    }
}

impl EdgeIdHolder for u64 {
    fn from_edge_id(edge: EdgeId) -> Self {
        edge.int_id()
    }

    fn into_edge_id(self) -> EdgeId {
        EdgeId::new(self)
    }
}

/// A compact position. Mutations use exclusive Rust access in place of
/// the upstream per-entry lock, while retaining its reserved offset bit.
#[repr(C, packed)]
#[derive(Clone, Copy)]
pub struct EdgeInfo<I: EdgeIdHolder = EdgeId> {
    edge_id: I,
    offset: u32,
}

impl<I: EdgeIdHolder> EdgeInfo<I> {
    pub fn new(edge: EdgeId, offset: u32) -> Self {
        let result = Self {
            edge_id: I::from_edge_id(edge),
            offset: offset & !LOCK_BIT,
        };
        debug_assert!(edge.is_valid() || result.clean() || result.removed());
        result
    }

    pub fn conjugate(&self, graph: &PositionGraph, k: u32) -> Self {
        if !self.valid() {
            return Self::new(
                EdgeId::NONE,
                if self.removed() { TOMBSTONE } else { CLEARED },
            );
        }

        let edge = self.edge();
        let offset = graph
            .edge_length(edge)
            .wrapping_add(graph.master().k() as usize)
            .wrapping_sub(k as usize)
            .wrapping_sub(self.offset() as usize);
        Self::new(graph.conjugate_edge(edge), offset as u32)
    }

    pub fn edge(&self) -> EdgeId {
        self.edge_id.into_edge_id()
    }

    pub fn offset(&self) -> u32 {
        self.offset
    }

    pub fn clear(&mut self) {
        self.offset = CLEARED;
        self.edge_id = I::from_edge_id(EdgeId::NONE);
    }

    pub fn clean(&self) -> bool {
        self.offset() == CLEARED
    }

    pub fn remove(&mut self) {
        self.offset = TOMBSTONE;
        self.edge_id = I::from_edge_id(EdgeId::NONE);
    }

    pub fn removed(&self) -> bool {
        self.offset() == TOMBSTONE
    }

    pub fn valid(&self) -> bool {
        !self.clean() && !self.removed()
    }
}

impl<I: EdgeIdHolder> Default for EdgeInfo<I> {
    fn default() -> Self {
        Self::new(EdgeId::NONE, CLEARED)
    }
}

impl<I: EdgeIdHolder> Serializer for EdgeInfo<I> {
    fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        let id = self.edge_id;
        id.write(writer)?;
        self.offset().write(writer)
    }

    fn read<R: Read + ?Sized>(reader: &mut R) -> io::Result<Self> {
        let id = I::read(reader)?;
        let offset = u32::read(reader)? & !LOCK_BIT;
        let entry = Self {
            edge_id: id,
            offset,
        };
        if entry.valid() && !entry.edge().is_valid() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid stored edge position",
            ));
        }
        Ok(entry)
    }
}

impl<I: EdgeIdHolder> fmt::Display for EdgeInfo<I> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "EdgeInfo[{}, {}]", self.edge(), self.offset())
    }
}

pub struct GraphInverter<'a> {
    graph: &'a PositionGraph,
    k: u32,
}

impl<'a> GraphInverter<'a> {
    pub fn new(graph: &'a PositionGraph, k: u32) -> Self {
        Self { graph, k }
    }

    pub fn invert<K, I: EdgeIdHolder>(&self, entry: &EdgeInfo<I>, _key: &K) -> EdgeInfo<I> {
        entry.conjugate(self.graph, self.k)
    }
}

pub struct KmerFreeEdgeIndex<I: EdgeIdHolder = EdgeId> {
    base: PerfectHashMap<RtSeq, EdgeInfo<I>, Boophf, InvertableStoring>,
}

impl<I: EdgeIdHolder> KmerFreeEdgeIndex<I> {
    pub fn new(k: u32) -> Self {
        Self {
            base: PerfectHashMap::new(k),
        }
    }

    pub fn k(&self) -> u32 {
        self.base.k()
    }

    pub fn install_index(&mut self, index: KmerIndex<RtSeq, Boophf>) {
        self.base.install_index(index);
    }

    pub fn valid(&self, kwh: &PositionKey<'_>) -> bool {
        self.base.valid(kwh)
    }

    pub fn construct_kwh(&self, kmer: RtSeq) -> PositionKey<'_> {
        self.base.construct_kwh(kmer)
    }

    pub fn get_value(&self, graph: &PositionGraph, kwh: &PositionKey<'_>) -> EdgeInfo<I> {
        let inverter = GraphInverter::new(graph, self.k());
        self.base
            .get_value_with(kwh, |entry, key| inverter.invert(entry, key))
    }

    pub fn put_value(&mut self, graph: &PositionGraph, kmer: RtSeq, pos: &EdgeInfo<I>) {
        let inverter = GraphInverter::new(graph, self.k());
        let (base, values) = self.base.split_mut();
        let kwh = base.construct_invertable_kwh(kmer);
        InvertableStoring::set_value_with(values, &kwh, pos, |entry, key| {
            inverter.invert(entry, key)
        });
    }

    pub fn contains(&self, graph: &PositionGraph, kwh: &PositionKey<'_>) -> bool {
        self.lookup_position(graph, kwh).is_some()
    }

    pub(crate) fn lookup_position(
        &self,
        graph: &PositionGraph,
        kwh: &PositionKey<'_>,
    ) -> Option<EdgeInfo<I>> {
        if !self.valid(kwh) {
            return None;
        }
        let raw_entry = *self.base.get_raw_value_reference(kwh);
        if !raw_entry.valid() {
            return None;
        }
        let entry = if kwh.is_minimal() {
            raw_entry
        } else {
            if !graph.contains_edge(raw_entry.edge()) {
                return None;
            }
            raw_entry.conjugate(graph, self.k())
        };
        contains_position(graph, entry, kwh.key()).then_some(entry)
    }

    pub fn put_in_index(
        &mut self,
        graph: &PositionGraph,
        kmer: RtSeq,
        edge: EdgeId,
        offset: usize,
    ) {
        let inverter = GraphInverter::new(graph, self.k());
        let (base, values) = self.base.split_mut();
        let kwh = base.construct_invertable_kwh(kmer);
        let idx = kwh.idx();
        if !base.valid(idx) || values[idx].removed() {
            return;
        }

        if values[idx].clean() {
            let pos = EdgeInfo::new(edge, offset as u32);
            InvertableStoring::set_value_with(values, &kwh, &pos, |entry, key| {
                inverter.invert(entry, key)
            });
        } else if graph.contains_edge(values[idx].edge()) {
            let pos = InvertableStoring::get_value_with(values, &kwh, |entry, key| {
                inverter.invert(entry, key)
            });
            if contains_position(graph, pos, &kmer) {
                values[idx].remove();
            }
        }
    }

    pub(super) fn clear_raw_value(&mut self, idx: usize) {
        self.base.values_mut()[idx].clear();
    }

    pub fn clear(&mut self) {
        self.base.clear();
    }

    pub fn bin_write(&self, writer: &mut impl Write) -> io::Result<()> {
        self.base.write(writer)
    }

    pub fn bin_read(&mut self, reader: &mut impl Read) -> io::Result<()> {
        self.base = PerfectHashMap::read(reader)?;
        Ok(())
    }
}

fn contains_position<I: EdgeIdHolder>(
    graph: &PositionGraph,
    entry: EdgeInfo<I>,
    kmer: &RtSeq,
) -> bool {
    if !entry.valid() {
        return false;
    }
    let Some(data) = graph.get_edge_data(entry.edge()) else {
        return false;
    };
    data.nucls().contains_packed(kmer, entry.offset() as usize)
}

pub struct KmerStoringEdgeIndex<I: EdgeIdHolder = EdgeId> {
    base: KeyStoringMap<RtSeq, EdgeInfo<I>, Boophf, InvertableStoring>,
}

impl<I: EdgeIdHolder> KmerStoringEdgeIndex<I> {
    pub fn new(k: u32) -> Self {
        Self {
            base: KeyStoringMap::new(k),
        }
    }

    pub fn base(&self) -> &KeyStoringMap<RtSeq, EdgeInfo<I>, Boophf, InvertableStoring> {
        &self.base
    }

    pub fn base_mut(
        &mut self,
    ) -> &mut KeyStoringMap<RtSeq, EdgeInfo<I>, Boophf, InvertableStoring> {
        &mut self.base
    }

    pub fn construct_kwh(&self, kmer: RtSeq) -> PositionKey<'_> {
        self.base.construct_kwh(kmer)
    }

    pub fn contains(&self, kwh: &PositionKey<'_>) -> bool {
        self.base.valid(kwh) && self.base.get_raw_value_reference(kwh).valid()
    }

    pub fn bin_write(&self, writer: &mut (impl Write + Seek)) -> io::Result<()> {
        self.base.index_wrapper().index().serialize(writer)?;
        self.base.size().write_raw(writer)?;
        self.base.bin_write_kmers(writer)
    }

    pub fn bin_read(
        &mut self,
        reader: &mut (impl Read + Seek),
        file_name: &Path,
    ) -> io::Result<()> {
        let mut index = KmerIndex::new();
        index.deserialize(reader)?;
        let count = usize::read_raw(reader)?;
        if count != index.size() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "edge positions do not match index size",
            ));
        }
        let base = PerfectHashMap::with_index(self.base.k(), index);
        let kmers = KeyStoringMap::<RtSeq, EdgeInfo<I>, Boophf, InvertableStoring>::bin_read_kmers(
            reader, file_name,
        )?;
        self.base.replace_from_archive(base, kmers)
    }

    pub fn put_in_index(
        &mut self,
        graph: &PositionGraph,
        kmer: RtSeq,
        edge: EdgeId,
        offset: usize,
    ) {
        let (idx, is_minimal) = {
            let kwh = self.construct_kwh(kmer);
            if !self.base.valid(&kwh) {
                return;
            }
            (kwh.idx(), kwh.is_minimal())
        };
        let k = self.base.k();
        let entry = &mut self.base.values_mut()[idx];
        if entry.removed() {
            return;
        }
        if entry.clean() {
            let pos = EdgeInfo::new(edge, offset as u32);
            *entry = if is_minimal {
                pos
            } else {
                pos.conjugate(graph, k)
            };
        } else {
            entry.remove();
        }
    }
}
