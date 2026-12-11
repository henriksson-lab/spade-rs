// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::iter::{Fuse, FusedIterator};

use super::graph_core::EdgeId;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::sequence::Sequence;

/// Sequence access required by the graph k-mer iterators.
pub trait KmerGraph {
    fn k(&self) -> usize;
    fn edge_nucls(&self, edge: EdgeId) -> &Sequence;
    fn edges(&self) -> impl Iterator<Item = EdgeId> + '_;
}

#[derive(Clone, Default)]
pub struct KmerIterator {
    seq: Sequence,
    k: usize,
    pos: Option<usize>,
    kmer: RtSeq,
}

impl KmerIterator {
    pub fn new(k: usize) -> Self {
        Self {
            k,
            ..Self::default()
        }
    }

    pub fn from_sequence(seq: &Sequence, k: usize) -> Self {
        let mut result = Self::new(k);
        result.reset(seq);
        result
    }

    pub fn good(&self) -> bool {
        self.pos.is_some()
    }

    pub fn reset(&mut self, seq: &Sequence) {
        self.seq = seq.clone();
        if self.k == 0 || self.seq.size() < self.k {
            self.pos = None;
            return;
        }

        self.kmer = seq.start_runtime(self.k);
        self.pos = Some(self.k - 1);
    }

    fn increment(&mut self) {
        let Some(pos) = self.pos else {
            return;
        };
        let next = pos + 1;
        if next >= self.seq.size() {
            self.pos = None;
            return;
        }

        self.kmer <<= self.seq.get(next);
        self.pos = Some(next);
    }

    /// Matches C++ `kmer_iterator::dereference()`.
    pub fn current(&self) -> Option<&RtSeq> {
        self.good().then_some(&self.kmer)
    }
}

impl PartialEq for KmerIterator {
    /// Matches C++ `kmer_iterator::equal(const kmer_iterator&) const`.
    fn eq(&self, other: &Self) -> bool {
        if self.pos != other.pos {
            return false;
        }
        if self.pos.is_none() {
            return true;
        }
        self.k == other.k && self.seq == other.seq
    }
}

impl Eq for KmerIterator {}

impl Iterator for KmerIterator {
    type Item = RtSeq;

    fn next(&mut self) -> Option<Self::Item> {
        let kmer = *self.current()?;
        self.increment();
        Some(kmer)
    }
}

/// Walks an edge range in order and rolls k-mers within each edge.
pub struct KmerGraphIterator<'a, I: Iterator<Item = EdgeId>, G: KmerGraph + ?Sized> {
    edges: Fuse<I>,
    inner: KmerIterator,
    graph: &'a G,
}

impl<'a, I: Iterator<Item = EdgeId>, G: KmerGraph + ?Sized> KmerGraphIterator<'a, I, G> {
    pub fn new(edges: I, k: usize, graph: &'a G) -> Self {
        Self {
            edges: edges.fuse(),
            inner: KmerIterator::new(k),
            graph,
        }
    }
}

impl<I: Iterator<Item = EdgeId>, G: KmerGraph + ?Sized> Iterator for KmerGraphIterator<'_, I, G> {
    type Item = RtSeq;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(kmer) = self.inner.next() {
                return Some(kmer);
            }
            let edge = self.edges.next()?;
            self.inner.reset(self.graph.edge_nucls(edge));
        }
    }
}

impl<I: Iterator<Item = EdgeId>, G: KmerGraph + ?Sized> FusedIterator
    for KmerGraphIterator<'_, I, G>
{
}

/// Matches the C++ overload of `kmer_begin` taking an edge iterator pair.
pub fn kmer_begin_range<I: Iterator<Item = EdgeId>, G: KmerGraph + ?Sized>(
    edges: I,
    graph: &G,
    k: usize,
) -> KmerGraphIterator<'_, I, G> {
    KmerGraphIterator::new(edges, if k == 0 { graph.k() } else { k }, graph)
}

pub fn kmer_begin<G: KmerGraph + ?Sized>(
    graph: &G,
    k: usize,
) -> KmerGraphIterator<'_, impl Iterator<Item = EdgeId> + '_, G> {
    kmer_begin_range(graph.edges(), graph, k)
}

pub fn kp1mer_begin<G: KmerGraph + ?Sized>(
    graph: &G,
) -> KmerGraphIterator<'_, impl Iterator<Item = EdgeId> + '_, G> {
    kmer_begin_range(graph.edges(), graph, graph.k() + 1)
}

/// Matches the C++ overload of `kmer_begin` taking a single edge.
pub fn kmer_begin_edge<G: KmerGraph + ?Sized>(edge: EdgeId, graph: &G, k: usize) -> KmerIterator {
    KmerIterator::from_sequence(graph.edge_nucls(edge), if k == 0 { graph.k() } else { k })
}

/// Matches the C++ overload of `kp1mer_begin` taking a single edge.
pub fn kp1mer_begin_edge<G: KmerGraph + ?Sized>(edge: EdgeId, graph: &G) -> KmerIterator {
    KmerIterator::from_sequence(graph.edge_nucls(edge), graph.k() + 1)
}
