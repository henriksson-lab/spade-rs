// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::path::Path;
use std::sync::{Arc, RwLock, RwLockReadGuard, Weak};

use super::edge_index_refiller::EdgeIndexRefiller;
use crate::common::assembly_graph::core::action_handlers::{ActionHandler, GraphActionHandler};
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::core::observable_graph::{HandlerId, ObservableGraph};
use crate::common::assembly_graph::index::edge_info_updater::EdgeInfoUpdater;
use crate::common::assembly_graph::index::edge_position_index::{
    EdgeIdHolder, KmerFreeEdgeIndex, PositionGraph,
};
use crate::common::io::binary::Serializer;
use crate::common::kmer_index::ph_map::storing_traits::InvertableStoring;
use crate::common::sequence::rtseq::RtSeq;

enum InnerIndex {
    Empty,
    Small(KmerFreeEdgeIndex<u32>),
    Large(KmerFreeEdgeIndex<u64>),
}

impl InnerIndex {
    fn k(&self) -> Option<u32> {
        match self {
            Self::Empty => None,
            Self::Small(index) => Some(index.k()),
            Self::Large(index) => Some(index.k()),
        }
    }

    fn get(&self, graph: &PositionGraph, kmer: &RtSeq) -> (EdgeId, usize) {
        match self {
            Self::Empty => (EdgeId::NONE, EdgeIndex::NOT_FOUND),
            Self::Small(index) => get_position(index, graph, kmer),
            Self::Large(index) => get_position(index, graph, kmer),
        }
    }

    fn contains(&self, graph: &PositionGraph, kmer: &RtSeq) -> bool {
        match self {
            Self::Empty => false,
            Self::Small(index) => contains_kmer(index, graph, kmer),
            Self::Large(index) => contains_kmer(index, graph, kmer),
        }
    }

    fn update_kmers(&mut self, graph: &PositionGraph, edge: EdgeId) {
        match self {
            Self::Empty => {}
            Self::Small(index) => EdgeInfoUpdater.update_kmers(graph, edge, index),
            Self::Large(index) => EdgeInfoUpdater.update_kmers(graph, edge, index),
        }
    }

    fn delete_kmers(&mut self, graph: &PositionGraph, edge: EdgeId) {
        match self {
            Self::Empty => {}
            Self::Small(index) => EdgeInfoUpdater.delete_kmers(graph, edge, index),
            Self::Large(index) => EdgeInfoUpdater.delete_kmers(graph, edge, index),
        }
    }

    fn write(&self, writer: &mut impl Write) -> io::Result<()> {
        match self {
            Self::Empty => Err(io::Error::new(
                io::ErrorKind::NotConnected,
                "edge index is empty",
            )),
            Self::Small(index) => {
                b'0'.write(writer)?;
                index.bin_write(writer)
            }
            Self::Large(index) => {
                b'1'.write(writer)?;
                index.bin_write(writer)
            }
        }
    }

    fn read(reader: &mut impl Read) -> io::Result<Self> {
        // The native index uses formatted C++ stream I/O for this one marker.
        // Earlier Rust writers emitted a raw boolean byte in the same position.
        let large = match u8::read(reader)? {
            b'0' | 0 => false,
            b'1' | 1 => true,
            marker => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid edge index width marker: {marker:#04x}"),
                ));
            }
        };
        if large {
            let mut index = KmerFreeEdgeIndex::new(u32::MAX);
            index.bin_read(reader)?;
            Ok(Self::Large(index))
        } else {
            let mut index = KmerFreeEdgeIndex::new(u32::MAX);
            index.bin_read(reader)?;
            Ok(Self::Small(index))
        }
    }
}

/// Stores the unique graph position of each indexed k-mer.
pub struct EdgeIndex {
    inner: Arc<RwLock<InnerIndex>>,
    refiller: EdgeIndexRefiller,
}

impl EdgeIndex {
    pub const NOT_FOUND: usize = usize::MAX;

    pub fn new(workdir: &Path) -> Self {
        Self::with_refiller(EdgeIndexRefiller::new(workdir))
    }

    pub fn with_threads(workdir: &Path, nthreads: usize) -> Self {
        Self::with_refiller(EdgeIndexRefiller::with_threads(workdir, nthreads))
    }

    fn with_refiller(refiller: EdgeIndexRefiller) -> Self {
        Self {
            inner: Arc::new(RwLock::new(InnerIndex::Empty)),
            refiller,
        }
    }

    /// Registers the graph event hooks without retaining the graph in the
    /// index. The registration expires when its index is dropped.
    pub fn attach(&self, graph: &mut ObservableGraph<DeBruijnDataMaster>) -> HandlerId {
        graph.add_action_handler(GraphActionHandler::new(
            "EdgeIndex",
            EdgeIndexHandler(Arc::downgrade(&self.inner)),
        ))
    }

    /// The standard index k is the graph k plus one, including before refill.
    pub fn k(&self, graph: &PositionGraph) -> usize {
        graph.master().k() as usize + 1
    }

    pub fn indexed_k(&self) -> Option<u32> {
        self.inner.read().expect("edge index lock poisoned").k()
    }

    pub fn contains(&self, graph: &PositionGraph, kmer: &RtSeq) -> bool {
        self.view(graph).contains(kmer)
    }

    pub fn get(&self, graph: &PositionGraph, kmer: &RtSeq) -> (EdgeId, usize) {
        self.view(graph).get(kmer)
    }

    /// Keeps the shared index lock across a sequence of lookups.
    pub fn view<'a>(&'a self, graph: &'a PositionGraph) -> EdgeIndexView<'a> {
        EdgeIndexView {
            graph,
            inner: self.inner.read().expect("edge index lock poisoned"),
        }
    }

    pub fn refill(&self, graph: &PositionGraph) -> io::Result<()> {
        self.refill_with_k(
            graph,
            u32::try_from(self.k(graph)).map_err(io::Error::other)?,
        )
    }

    pub fn refill_with_k(&self, graph: &PositionGraph, k: u32) -> io::Result<()> {
        self.refill_impl(graph, k, None)
    }

    pub fn refill_edges(&self, graph: &PositionGraph, edges: &[EdgeId]) -> io::Result<()> {
        self.refill_impl(
            graph,
            u32::try_from(self.k(graph)).map_err(io::Error::other)?,
            Some(edges),
        )
    }

    fn refill_impl(
        &self,
        graph: &PositionGraph,
        k: u32,
        edges: Option<&[EdgeId]>,
    ) -> io::Result<()> {
        let count = k as usize != self.k(graph);
        let inner = if graph.max_eid() > u64::from(u32::MAX) {
            let mut index = KmerFreeEdgeIndex::new(k);
            self.refill_inner(&mut index, graph, edges, count)?;
            InnerIndex::Large(index)
        } else {
            let mut index = KmerFreeEdgeIndex::new(k);
            self.refill_inner(&mut index, graph, edges, count)?;
            InnerIndex::Small(index)
        };
        *self.inner.write().expect("edge index lock poisoned") = inner;
        Ok(())
    }

    fn refill_inner<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
        edges: Option<&[EdgeId]>,
        count: bool,
    ) -> io::Result<()> {
        match edges {
            Some(edges) => self.refiller.refill_edges(index, graph, edges, count),
            None => self.refiller.refill(index, graph, count),
        }
    }

    pub fn clear(&self) {
        *self.inner.write().expect("edge index lock poisoned") = InnerIndex::Empty;
    }

    pub const fn is_invertable() -> bool {
        InvertableStoring::is_invertable()
    }

    pub fn bin_write(&self, writer: &mut impl Write) -> io::Result<()> {
        self.inner
            .read()
            .expect("edge index lock poisoned")
            .write(writer)
    }

    pub fn bin_read(&self, reader: &mut impl Read) -> io::Result<()> {
        let mut inner = self.inner.write().expect("edge index lock poisoned");
        if !matches!(*inner, InnerIndex::Empty) {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                "edge index is already filled",
            ));
        }
        *inner = InnerIndex::read(reader)?;
        Ok(())
    }
}

pub struct EdgeIndexView<'a> {
    graph: &'a PositionGraph,
    inner: RwLockReadGuard<'a, InnerIndex>,
}

impl EdgeIndexView<'_> {
    pub fn contains(&self, kmer: &RtSeq) -> bool {
        self.inner.contains(self.graph, kmer)
    }

    pub fn get(&self, kmer: &RtSeq) -> (EdgeId, usize) {
        self.inner.get(self.graph, kmer)
    }
}

struct EdgeIndexHandler(Weak<RwLock<InnerIndex>>);

impl ActionHandler<DeBruijnDataMaster> for EdgeIndexHandler {
    fn is_alive(&self) -> bool {
        self.0.strong_count() != 0
    }

    fn handle_add_edge(&mut self, graph: &mut PositionGraph, edge: EdgeId) {
        if let Some(inner) = self.0.upgrade() {
            inner
                .write()
                .expect("edge index lock poisoned")
                .update_kmers(graph, edge);
        }
    }

    fn handle_delete_edge(&mut self, graph: &mut PositionGraph, edge: EdgeId) {
        if let Some(inner) = self.0.upgrade() {
            inner
                .write()
                .expect("edge index lock poisoned")
                .delete_kmers(graph, edge);
        }
    }
}

fn get_position<I: EdgeIdHolder>(
    index: &KmerFreeEdgeIndex<I>,
    graph: &PositionGraph,
    kmer: &RtSeq,
) -> (EdgeId, usize) {
    if kmer.size() == index.k() as usize {
        let kwh = index.construct_kwh(*kmer);
        if let Some(entry) = index.lookup_position(graph, &kwh) {
            return (entry.edge(), entry.offset() as usize);
        }
    }
    (EdgeId::NONE, EdgeIndex::NOT_FOUND)
}

fn contains_kmer<I: EdgeIdHolder>(
    index: &KmerFreeEdgeIndex<I>,
    graph: &PositionGraph,
    kmer: &RtSeq,
) -> bool {
    kmer.size() == index.k() as usize && index.contains(graph, &index.construct_kwh(*kmer))
}
