// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::edge_position_index::{
    EdgeIdHolder, GraphInverter, KmerFreeEdgeIndex, KmerStoringEdgeIndex, PositionGraph,
};
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::core::graph_iterators::IterationHelper;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::sequence::Sequence;

pub trait PositionUpdates {
    fn k(&self) -> u32;
    fn put_in_index(&mut self, graph: &PositionGraph, kmer: RtSeq, edge: EdgeId, offset: usize);
    fn position_to_clear(&self, graph: &PositionGraph, kmer: RtSeq, edge: EdgeId) -> Option<usize>;
    fn clear_raw_value(&mut self, idx: usize);
}

impl<I: EdgeIdHolder> PositionUpdates for KmerFreeEdgeIndex<I> {
    fn k(&self) -> u32 {
        KmerFreeEdgeIndex::k(self)
    }

    fn put_in_index(&mut self, graph: &PositionGraph, kmer: RtSeq, edge: EdgeId, offset: usize) {
        KmerFreeEdgeIndex::put_in_index(self, graph, kmer, edge, offset);
    }

    fn position_to_clear(&self, graph: &PositionGraph, kmer: RtSeq, edge: EdgeId) -> Option<usize> {
        let kwh = self.construct_kwh(kmer);
        if !self.contains(graph, &kwh) {
            return None;
        }
        (self.get_value(graph, &kwh).edge() == edge).then(|| kwh.idx())
    }

    fn clear_raw_value(&mut self, idx: usize) {
        KmerFreeEdgeIndex::clear_raw_value(self, idx);
    }
}

impl<I: EdgeIdHolder> PositionUpdates for KmerStoringEdgeIndex<I> {
    fn k(&self) -> u32 {
        self.base().k()
    }

    fn put_in_index(&mut self, graph: &PositionGraph, kmer: RtSeq, edge: EdgeId, offset: usize) {
        KmerStoringEdgeIndex::put_in_index(self, graph, kmer, edge, offset);
    }

    fn position_to_clear(&self, graph: &PositionGraph, kmer: RtSeq, edge: EdgeId) -> Option<usize> {
        let kwh = self.construct_kwh(kmer);
        if !self.contains(&kwh) {
            return None;
        }
        let raw_entry = self.base().get_raw_value_reference(&kwh);
        if !graph.contains_edge(raw_entry.edge()) {
            return None;
        }
        let inverter = GraphInverter::new(graph, self.k());
        let entry = self
            .base()
            .get_value_with(&kwh, |entry, key| inverter.invert(entry, key));
        (entry.edge() == edge).then(|| kwh.idx())
    }

    fn clear_raw_value(&mut self, idx: usize) {
        self.base_mut().values_mut()[idx].clear();
    }
}

pub struct EdgeInfoUpdater;

impl EdgeInfoUpdater {
    fn delete_if_equal(
        &self,
        graph: &PositionGraph,
        kmer: RtSeq,
        edge: EdgeId,
        index: &mut impl PositionUpdates,
    ) -> bool {
        let Some(idx) = index.position_to_clear(graph, kmer, edge) else {
            return false;
        };
        index.clear_raw_value(idx);
        true
    }

    fn update_kmers_in_sequence(
        &self,
        graph: &PositionGraph,
        nucls: &Sequence,
        edge: EdgeId,
        index: &mut impl PositionUpdates,
    ) {
        let k = index.k() as usize;
        if k == 0 || nucls.size() < k {
            return;
        }
        let mut kmer: RtSeq = nucls.start_runtime(k);
        if kmer.is_minimal() {
            index.put_in_index(graph, kmer, edge, 0);
        }
        for i in k..nucls.size() {
            kmer <<= nucls.get(i);
            if kmer.is_minimal() {
                index.put_in_index(graph, kmer, edge, i - k + 1);
            }
        }
    }

    fn delete_kmers_in_sequence(
        &self,
        graph: &PositionGraph,
        nucls: &Sequence,
        edge: EdgeId,
        index: &mut impl PositionUpdates,
    ) {
        let k = index.k() as usize;
        if k == 0 || nucls.size() < k {
            return;
        }
        let mut kmer: RtSeq = nucls.start_runtime(k);
        self.delete_if_equal(graph, kmer, edge, index);
        for i in k..nucls.size() {
            kmer <<= nucls.get(i);
            self.delete_if_equal(graph, kmer, edge, index);
        }
    }

    pub fn update_kmers(
        &self,
        graph: &PositionGraph,
        edge: EdgeId,
        index: &mut impl PositionUpdates,
    ) {
        self.update_kmers_in_sequence(graph, graph.edge_data(edge).nucls(), edge, index);
    }

    pub fn delete_kmers(
        &self,
        graph: &PositionGraph,
        edge: EdgeId,
        index: &mut impl PositionUpdates,
    ) {
        self.delete_kmers_in_sequence(graph, graph.edge_data(edge).nucls(), edge, index);
    }

    pub fn update_all(&self, graph: &PositionGraph, index: &mut impl PositionUpdates) {
        for edge in IterationHelper::<_, EdgeId>::new(graph).begin() {
            self.update_kmers(graph, edge, index);
        }
    }

    pub fn update(
        &self,
        graph: &PositionGraph,
        index: &mut impl PositionUpdates,
        edges: &[EdgeId],
    ) {
        for &edge in edges {
            self.update_kmers(graph, edge, index);
        }
    }
}
