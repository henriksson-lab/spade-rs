// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashMap;
use std::ops::{Deref, DerefMut};
use std::sync::{Arc, RwLock, Weak};

use super::action_handlers::GraphActionHandler;
use super::basic_graph_stats::GraphStatistics;
use super::coverage::CoverageIndex;
use super::debruijn_data::{DeBruijnDataMaster, DeBruijnEdgeData, DeBruijnVertexData};
use super::directions::DirectedGraph;
use super::graph_core::GraphCore;
use super::id_storage::IdStorage;
use super::kmer_iterator::KmerGraph;
use super::observable_graph::ObservableGraph;
use crate::common::sequence::sequence::Sequence;

pub use super::graph_core::{EdgeId, LinkId, VertexId};

pub(crate) type LinkEndpoints = RwLock<HashMap<LinkId, (EdgeId, EdgeId)>>;

pub struct Link {
    pub link: (EdgeId, EdgeId),
    pub overlap: u32,
    conjugate: LinkId,
}

impl Link {
    fn new(first: EdgeId, second: EdgeId, overlap: u32) -> Self {
        Self {
            link: (first, second),
            overlap,
            conjugate: LinkId::NONE,
        }
    }
}

pub struct DeBruijnGraph {
    graph: ObservableGraph<DeBruijnDataMaster>,
    lstorage: IdStorage<Link>,
    observed_link_endpoints: Weak<LinkEndpoints>,
}

pub type ConjugateDeBruijnGraph = DeBruijnGraph;
pub type Graph = ConjugateDeBruijnGraph;

/// Immutable graph data for parallel alignment and path operations.
#[derive(Clone, Copy)]
pub struct GraphView<'a> {
    core: &'a GraphCore<DeBruijnDataMaster>,
    links: &'a IdStorage<Link>,
}

impl<'a> GraphView<'a> {
    pub fn core(&self) -> &'a GraphCore<DeBruijnDataMaster> {
        self.core
    }

    pub fn k(&self) -> u32 {
        self.core.master().k()
    }

    pub fn edge_nucls(&self, edge: EdgeId) -> &'a Sequence {
        self.core.edge_data(edge).nucls()
    }

    pub fn link_length(&self, vertex: VertexId, incoming: EdgeId, outgoing: EdgeId) -> usize {
        let vertex_data = self.core.vertex_data(vertex);
        if !vertex_data.has_complex_overlap() {
            return vertex_data.overlap() as usize;
        }
        for &id in vertex_data.links() {
            let link = self.links.at(id.int_id());
            if link.link == (incoming, outgoing) {
                return link.overlap as usize;
            }
        }
        panic!("Link {incoming} -> {outgoing} was not found for vertex {vertex}");
    }
}

impl Deref for GraphView<'_> {
    type Target = GraphCore<DeBruijnDataMaster>;

    fn deref(&self) -> &Self::Target {
        self.core
    }
}

impl DeBruijnGraph {
    const LINK_ID_BIAS: u64 = 3;

    pub fn new(k: u32) -> Self {
        let mut graph = ObservableGraph::new(DeBruijnDataMaster::new(k));
        graph.add_action_handler(GraphActionHandler::new("CoverageIndex", CoverageIndex));
        Self {
            graph,
            lstorage: IdStorage::new(Self::LINK_ID_BIAS),
            observed_link_endpoints: Weak::new(),
        }
    }

    pub fn view(&self) -> GraphView<'_> {
        GraphView {
            core: &self.graph,
            links: &self.lstorage,
        }
    }

    /// Clears topology and the overlap records owned by that topology.
    pub fn clear(&mut self) {
        self.graph.clear();
        self.lstorage = IdStorage::new(Self::LINK_ID_BIAS);
        if let Some(endpoints) = self.observed_link_endpoints.upgrade() {
            endpoints.write().expect("overlap link endpoints").clear();
        }
    }

    pub fn coverage_index(&self) -> CoverageIndex {
        CoverageIndex
    }

    pub fn coverage(&self, edge: EdgeId) -> f64 {
        self.coverage_index().coverage(&self.graph, edge)
    }

    pub fn set_raw_coverage(&mut self, edge: EdgeId, coverage: u32) {
        CoverageIndex.set_raw_coverage(self.graph.core_mut(), edge, coverage);
    }

    pub fn inc_raw_coverage(&mut self, edge: EdgeId, count: u32) {
        CoverageIndex.inc_raw_coverage(self.graph.core_mut(), edge, count);
    }

    pub fn kmer_multiplicity(&self, edge: EdgeId) -> u64 {
        u64::from(self.coverage_index().raw_coverage(&self.graph, edge))
    }

    pub fn set_overlap(&mut self, vertex: VertexId, overlap: u32) {
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .set_overlap(overlap);
    }

    pub fn add_link(&mut self, first: EdgeId, second: EdgeId, overlap: u32) -> LinkId {
        let forward = LinkId::new(self.lstorage.create(Link::new(first, second, overlap)));
        let second_rc = self.conjugate_edge(second);
        if first == second_rc {
            self.lstorage.at_mut(forward.int_id()).conjugate = forward;
            self.refresh_observed_link_endpoints(forward);
            return forward;
        }
        let first_rc = self.conjugate_edge(first);
        let conjugate = LinkId::new(
            self.lstorage
                .create(Link::new(second_rc, first_rc, overlap)),
        );
        self.lstorage.at_mut(forward.int_id()).conjugate = conjugate;
        self.lstorage.at_mut(conjugate.int_id()).conjugate = forward;
        self.refresh_observed_link_endpoints(forward);
        forward
    }

    pub(crate) fn observe_link_endpoints(&mut self) -> Arc<LinkEndpoints> {
        if let Some(endpoints) = self.observed_link_endpoints.upgrade() {
            return endpoints;
        }
        let endpoints = Arc::new(RwLock::new(
            self.lstorage
                .ids()
                .map(|id| (LinkId::new(id), self.lstorage.at(id).link))
                .collect(),
        ));
        self.observed_link_endpoints = Arc::downgrade(&endpoints);
        endpoints
    }

    fn refresh_observed_link_endpoints(&self, id: LinkId) {
        let Some(endpoints) = self.observed_link_endpoints.upgrade() else {
            return;
        };
        let link = self.link(id);
        let conjugate = self.link(link.conjugate);
        let mut endpoints = endpoints.write().expect("overlap link endpoints");
        endpoints.insert(id, link.link);
        endpoints.insert(link.conjugate, conjugate.link);
    }

    pub fn conjugate_link(&self, id: LinkId) -> LinkId {
        self.link(id).conjugate
    }

    pub fn add_vertex_link(&mut self, vertex: VertexId, id: LinkId) {
        self.graph.core_mut().vertex_data_mut(vertex).add_link(id);
    }

    pub fn add_links(&mut self, vertex: VertexId, links: &[LinkId]) {
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .add_links(links);
    }

    pub fn move_links(&mut self, vertex: VertexId) -> Vec<LinkId> {
        self.graph.core_mut().vertex_data_mut(vertex).move_links()
    }

    pub fn clear_links(&mut self, vertex: VertexId) {
        self.graph.core_mut().vertex_data_mut(vertex).clear_links();
    }

    pub fn erase_links_with_inedge(&mut self, vertex: VertexId, edge: EdgeId) {
        let storage = &self.lstorage;
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .links_mut()
            .retain(|id| storage.at(id.int_id()).link.0 != edge);
    }

    pub fn erase_links_with_outedge(&mut self, vertex: VertexId, edge: EdgeId) {
        let storage = &self.lstorage;
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .links_mut()
            .retain(|id| storage.at(id.int_id()).link.1 != edge);
    }

    pub fn replace_outedge_in_links(&mut self, vertex: VertexId, old: EdgeId, new: EdgeId) {
        let conjugate_new = self.conjugate_edge(new);
        let links = self.graph.vertex_data(vertex).links();
        for &id in links {
            let link = self.lstorage.at_mut(id.int_id());
            if link.link.1 == old {
                link.link.1 = new;
                let conjugate = link.conjugate;
                self.lstorage.at_mut(conjugate.int_id()).link.0 = conjugate_new;
                self.refresh_observed_link_endpoints(id);
            }
        }
    }

    pub fn replace_inedge_in_links(&mut self, vertex: VertexId, old: EdgeId, new: EdgeId) {
        let conjugate_new = self.conjugate_edge(new);
        let links = self.graph.vertex_data(vertex).links();
        for &id in links {
            let link = self.lstorage.at_mut(id.int_id());
            if link.link.0 == old {
                link.link.0 = new;
                let conjugate = link.conjugate;
                self.lstorage.at_mut(conjugate.int_id()).link.1 = conjugate_new;
                self.refresh_observed_link_endpoints(id);
            }
        }
    }

    pub fn links(&self, vertex: VertexId) -> &[LinkId] {
        self.vertex_data(vertex).links()
    }

    pub fn link(&self, id: LinkId) -> &Link {
        self.lstorage.at(id.int_id())
    }

    pub fn is_complex(&self, vertex: VertexId) -> bool {
        self.vertex_data(vertex).has_complex_overlap()
    }

    pub fn link_length(&self, vertex: VertexId, incoming: EdgeId, outgoing: EdgeId) -> usize {
        self.view().link_length(vertex, incoming, outgoing)
    }

    pub fn lreserve(&mut self, size: usize) {
        self.lstorage.reserve(size);
    }

    pub fn link_size(&self) -> usize {
        self.lstorage.size()
    }

    pub fn conjugate_data(&self, data: &DeBruijnVertexData) -> DeBruijnVertexData {
        self.master()
            .conjugate_vertex_with(data, |id| self.conjugate_link(id))
    }

    pub fn merge_path(
        &mut self,
        path: &[EdgeId],
        safe_merging: bool,
        overlaps: Vec<u32>,
    ) -> EdgeId {
        let first = path[0];
        let last = path[path.len() - 1];
        let original_start = self.edge_start(first);
        let original_end = self.edge_end(last);
        let conjugate_first = self.conjugate_edge(first);
        let conjugate_last = self.conjugate_edge(last);
        let result = self.graph.merge_path(path, safe_merging, overlaps);

        let start = self.edge_start(result);
        let replaced_out = if start == original_start {
            first
        } else {
            conjugate_last
        };
        if self.is_complex(start) {
            self.replace_outedge_in_links(start, replaced_out, result);
        }
        let end = self.edge_end(result);
        let replaced_in = if end == original_end {
            last
        } else {
            conjugate_first
        };
        if self.is_complex(end) {
            self.replace_inedge_in_links(end, replaced_in, result);
        }
        result
    }

    pub fn add_vertex_overlap(&mut self, overlap: u32) -> VertexId {
        let overlap = if overlap == u32::MAX {
            self.k()
        } else {
            overlap
        };
        self.graph.add_vertex(
            DeBruijnVertexData::new(overlap),
            VertexId::NONE,
            VertexId::NONE,
        )
    }

    pub fn add_sequence_edge(&mut self, from: VertexId, to: VertexId, nucls: &Sequence) -> EdgeId {
        debug_assert!(nucls.size() > self.k() as usize);
        self.graph.add_edge(
            from,
            to,
            DeBruijnEdgeData::new(nucls.clone()),
            EdgeId::NONE,
            EdgeId::NONE,
        )
    }

    pub fn k(&self) -> u32 {
        self.view().k()
    }

    pub fn edge_nucls(&self, edge: EdgeId) -> &Sequence {
        self.view().edge_nucls(edge)
    }

    pub fn vertex_nucls(&self, vertex: VertexId) -> Sequence {
        if let Some(edge) = self.outgoing_edges(vertex).next() {
            return self.edge_nucls(edge).first(self.k() as usize);
        }
        if let Some(edge) = self.incoming_edges(vertex).next() {
            return self.edge_nucls(edge).last(self.k() as usize);
        }
        debug_assert!(false, "isolated vertex has no nucleotide sequence");
        Sequence::default()
    }
}

impl Deref for DeBruijnGraph {
    type Target = ObservableGraph<DeBruijnDataMaster>;

    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}

impl DerefMut for DeBruijnGraph {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.graph
    }
}

impl DirectedGraph for DeBruijnGraph {
    type EdgeId = EdgeId;
    type VertexId = VertexId;

    fn out_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.graph.outgoing_edges(vertex)
    }

    fn in_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.graph.incoming_edges(vertex)
    }

    fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.graph.outgoing_edge_count(vertex)
    }

    fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.graph.incoming_edge_count(vertex)
    }

    fn edge_start(&self, edge: EdgeId) -> VertexId {
        self.graph.edge_start(edge)
    }

    fn edge_end(&self, edge: EdgeId) -> VertexId {
        self.graph.edge_end(edge)
    }
}

impl GraphStatistics for DeBruijnGraph {
    fn edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.graph.edges()
    }

    fn canonical_edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.graph.canonical_edges()
    }

    fn length(&self, edge: EdgeId) -> usize {
        self.edge_length(edge)
    }

    fn coverage(&self, edge: EdgeId) -> f64 {
        self.coverage(edge)
    }
}

impl KmerGraph for DeBruijnGraph {
    fn k(&self) -> usize {
        self.k() as usize
    }

    fn edge_nucls(&self, edge: EdgeId) -> &Sequence {
        self.edge_nucls(edge)
    }

    fn edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.graph.edges()
    }
}
