// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt::{self, Write as _};
use std::io::{self, Read, Write};
use std::slice;

use super::directions::DirectedGraph;
use super::id_storage::IdStorage;
use crate::common::adt::small_pod_vector::SmallPodVector;
use crate::common::io::binary::Serializer;

macro_rules! graph_id {
    ($name:ident) => {
        #[repr(transparent)]
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(u64);

        impl $name {
            pub const NONE: Self = Self(0);

            pub const fn new(id: u64) -> Self {
                Self(id)
            }

            pub const fn int_id(self) -> u64 {
                self.0
            }

            pub const fn is_valid(self) -> bool {
                self.0 != 0
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                self.0.fmt(formatter)
            }
        }

        impl Serializer for $name {
            fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
                self.0.write(stream)
            }

            fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
                u64::read(stream).map(Self)
            }
        }
    };
}

graph_id!(VertexId);
graph_id!(EdgeId);
graph_id!(LinkId);

/// Data operations required by the paired graph structure.
pub trait DataMaster {
    type VertexData;
    type EdgeData;

    fn conjugate_vertex(&self, data: &Self::VertexData) -> Self::VertexData;
    fn conjugate_edge(&self, data: &Self::EdgeData) -> Self::EdgeData;
    fn is_self_conjugate(&self, data: &Self::EdgeData) -> bool;
    fn vertex_length(&self, data: &Self::VertexData) -> usize;
    fn edge_length(&self, data: &Self::EdgeData) -> usize;
}

/// Traverses the stored outgoing IDs directly or as conjugate incoming IDs.
pub struct ConjugateIterator<'a, M: DataMaster> {
    edges: slice::Iter<'a, EdgeId>,
    graph: &'a GraphCore<M>,
    conjugate: bool,
}

impl<M: DataMaster> Iterator for ConjugateIterator<'_, M> {
    type Item = EdgeId;

    fn next(&mut self) -> Option<EdgeId> {
        let edge = *self.edges.next()?;
        Some(if self.conjugate {
            self.graph.conjugate_edge(edge)
        } else {
            edge
        })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.edges.size_hint()
    }
}

impl<M: DataMaster> ExactSizeIterator for ConjugateIterator<'_, M> {}
impl<M: DataMaster> std::iter::FusedIterator for ConjugateIterator<'_, M> {}

struct PairedEdge<T> {
    end: VertexId,
    conjugate: EdgeId,
    data: T,
}

impl<T> PairedEdge<T> {
    fn new(end: VertexId, data: T) -> Self {
        Self {
            end,
            conjugate: EdgeId::NONE,
            data,
        }
    }
}

struct PairedVertex<T> {
    outgoing_edges: SmallPodVector<EdgeId>,
    conjugate: VertexId,
    data: T,
}

impl<T> PairedVertex<T> {
    fn new(data: T) -> Self {
        Self {
            outgoing_edges: SmallPodVector::new(),
            conjugate: VertexId::NONE,
            data,
        }
    }

    fn add_outgoing_edge(&mut self, edge: EdgeId) {
        let index = self
            .outgoing_edges
            .as_slice()
            .partition_point(|&id| id <= edge);
        self.outgoing_edges.insert(index, edge);
    }

    fn remove_outgoing_edge(&mut self, edge: EdgeId) -> bool {
        if let Some(index) = self.outgoing_edges.iter().position(|&id| id == edge) {
            self.outgoing_edges.erase(index);
            return true;
        }
        false
    }
}

/// Conjugate-paired graph storage. Edge start vertices are represented by the
/// end vertex of the conjugate edge.
pub struct GraphCore<M: DataMaster> {
    master: M,
    vstorage: IdStorage<PairedVertex<M::VertexData>>,
    estorage: IdStorage<PairedEdge<M::EdgeData>>,
}

impl<M: DataMaster> GraphCore<M> {
    const ID_BIAS: u64 = 3;

    pub fn new(master: M) -> Self {
        Self {
            master,
            vstorage: IdStorage::new(Self::ID_BIAS),
            estorage: IdStorage::new(Self::ID_BIAS),
        }
    }

    fn vertex(&self, id: VertexId) -> &PairedVertex<M::VertexData> {
        self.vstorage.at(id.int_id())
    }

    fn vertex_mut(&mut self, id: VertexId) -> &mut PairedVertex<M::VertexData> {
        self.vstorage.at_mut(id.int_id())
    }

    fn cvertex(&self, id: VertexId) -> &PairedVertex<M::VertexData> {
        self.vertex(self.conjugate_vertex(id))
    }

    fn edge(&self, id: EdgeId) -> &PairedEdge<M::EdgeData> {
        self.estorage.at(id.int_id())
    }

    fn edge_mut(&mut self, id: EdgeId) -> &mut PairedEdge<M::EdgeData> {
        self.estorage.at_mut(id.int_id())
    }

    pub fn size(&self) -> usize {
        self.vstorage.size()
    }

    pub fn e_size(&self) -> usize {
        self.estorage.size()
    }

    pub fn max_eid(&self) -> u64 {
        self.estorage.max_id()
    }

    pub fn max_vid(&self) -> u64 {
        self.vstorage.max_id()
    }

    pub fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        self.vstorage.ids().map(VertexId)
    }

    pub fn vertices_from(&self, min: VertexId) -> impl Iterator<Item = VertexId> + '_ {
        self.vstorage.ids_from(min.int_id()).map(VertexId)
    }

    pub fn canonical_vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        self.vertices()
            .filter(|&id| id <= self.conjugate_vertex(id))
    }

    pub fn vertices_where(
        &self,
        predicate: impl FnMut(&VertexId) -> bool,
    ) -> impl Iterator<Item = VertexId> {
        self.vertices().filter(predicate)
    }

    pub fn canonical_vertices_where(
        &self,
        predicate: impl FnMut(&VertexId) -> bool,
    ) -> impl Iterator<Item = VertexId> {
        self.canonical_vertices().filter(predicate)
    }

    pub fn edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.estorage.ids().map(EdgeId)
    }

    pub fn canonical_edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.edges().filter(|&id| id <= self.conjugate_edge(id))
    }

    pub fn edges_where(
        &self,
        predicate: impl FnMut(&EdgeId) -> bool,
    ) -> impl Iterator<Item = EdgeId> {
        self.edges().filter(predicate)
    }

    pub fn canonical_edges_where(
        &self,
        predicate: impl FnMut(&EdgeId) -> bool,
    ) -> impl Iterator<Item = EdgeId> {
        self.canonical_edges().filter(predicate)
    }

    pub fn clear_state(&mut self) {
        self.estorage.clear_state();
        self.vstorage.clear_state();
    }

    fn create_vertex(&mut self, data: M::VertexData, id1: VertexId, id2: VertexId) -> VertexId {
        let conjugate = self.master.conjugate_vertex(&data);
        self.create_vertex_pair(data, conjugate, id1, id2)
    }

    /// Add a vertex pair with explicitly supplied data on each strand.
    pub fn create_vertex_pair(
        &mut self,
        data1: M::VertexData,
        data2: M::VertexData,
        id1: VertexId,
        mut id2: VertexId,
    ) -> VertexId {
        if id1.is_valid() && !id2.is_valid() {
            id2 = VertexId(id1.int_id() + 1);
        }
        let vertex1 = PairedVertex::new(data1);
        let vertex2 = PairedVertex::new(data2);
        let vid1 = VertexId(if id1.is_valid() {
            self.vstorage.emplace(id1.int_id(), vertex1)
        } else {
            self.vstorage.create(vertex1)
        });
        let vid2 = VertexId(if id2.is_valid() {
            self.vstorage.emplace(id2.int_id(), vertex2)
        } else {
            self.vstorage.create(vertex2)
        });
        self.vertex_mut(vid1).conjugate = vid2;
        self.vertex_mut(vid2).conjugate = vid1;
        vid1
    }

    fn destroy_vertex(&mut self, vertex: VertexId) {
        let conjugate = self.conjugate_vertex(vertex);
        debug_assert!(self.is_dead_end(vertex) && self.is_dead_end(conjugate));
        self.vstorage.erase(vertex.int_id());
        self.vstorage.erase(conjugate.int_id());
    }

    fn add_single_edge(
        &mut self,
        start: VertexId,
        end: VertexId,
        data: M::EdgeData,
        id: EdgeId,
    ) -> EdgeId {
        let edge = PairedEdge::new(end, data);
        let eid = EdgeId(if id.is_valid() {
            self.estorage.emplace(id.int_id(), edge)
        } else {
            self.estorage.create(edge)
        });
        if start.is_valid() {
            self.vertex_mut(start).add_outgoing_edge(eid);
        }
        eid
    }

    pub(crate) fn destroy_edge(&mut self, edge: EdgeId, rc: EdgeId) {
        if edge != rc {
            self.estorage.erase(rc.int_id());
        }
        self.estorage.erase(edge.int_id());
    }

    fn additional_compress_condition(&self, vertex: VertexId) -> bool {
        !(self.edge_end(self.get_unique_outgoing_edge(vertex)) == self.conjugate_vertex(vertex)
            && self.edge_start(self.get_unique_incoming_edge(vertex))
                == self.conjugate_vertex(vertex))
    }

    pub fn hidden_add_vertex(
        &mut self,
        data: M::VertexData,
        at1: VertexId,
        at2: VertexId,
    ) -> VertexId {
        self.create_vertex(data, at1, at2)
    }

    pub fn hidden_delete_vertex(&mut self, vertex: VertexId) {
        self.destroy_vertex(vertex);
    }

    /// Create an edge pair whose endpoints can be linked later by construction.
    pub fn hidden_add_detached_edge(
        &mut self,
        data: M::EdgeData,
        at1: EdgeId,
        mut at2: EdgeId,
    ) -> EdgeId {
        if self.master().is_self_conjugate(&data) {
            let result = self.add_single_edge(VertexId::NONE, VertexId::NONE, data, at1);
            self.edge_mut(result).conjugate = result;
            return result;
        }
        let cdata = self.master().conjugate_edge(&data);
        let result = self.add_single_edge(VertexId::NONE, VertexId::NONE, data, at1);
        if at1.is_valid() && !at2.is_valid() {
            at2 = EdgeId(at1.int_id() + 1);
        }
        let rc = self.add_single_edge(VertexId::NONE, VertexId::NONE, cdata, at2);
        self.edge_mut(result).conjugate = rc;
        self.edge_mut(rc).conjugate = result;
        result
    }

    pub fn hidden_add_edge(
        &mut self,
        start: VertexId,
        end: VertexId,
        data: M::EdgeData,
        at1: EdgeId,
        mut at2: EdgeId,
    ) -> EdgeId {
        let rc_start = self.conjugate_vertex(end);
        if self.master().is_self_conjugate(&data) && start == rc_start {
            let result = self.add_single_edge(start, end, data, at1);
            self.edge_mut(result).conjugate = result;
            return result;
        }
        if at1.is_valid() && !at2.is_valid() {
            at2 = EdgeId(at1.int_id() + 1);
        }
        let cdata = self.master().conjugate_edge(&data);
        let result = self.add_single_edge(start, end, data, at1);
        let rc = self.add_single_edge(rc_start, self.conjugate_vertex(start), cdata, at2);
        self.edge_mut(result).conjugate = rc;
        self.edge_mut(rc).conjugate = result;
        result
    }

    pub fn hidden_delete_edge(&mut self, edge: EdgeId) {
        let rc = self.conjugate_edge(edge);
        let rc_start = self.conjugate_vertex(self.edge_end(edge));
        let start = self.conjugate_vertex(self.edge_end(rc));
        self.vertex_mut(start).remove_outgoing_edge(edge);
        self.vertex_mut(rc_start).remove_outgoing_edge(rc);
        self.destroy_edge(edge, rc);
    }

    pub fn hidden_delete_path(&mut self, edges: &[EdgeId], vertices: &[VertexId]) {
        for &edge in edges {
            self.hidden_delete_edge(edge);
        }
        for &vertex in vertices {
            self.hidden_delete_vertex(vertex);
        }
    }

    pub fn vreserve(&mut self, size: usize) {
        self.vstorage.reserve(size);
    }

    pub fn ereserve(&mut self, size: usize) {
        self.estorage.reserve(size);
    }

    pub fn reserve(&mut self, vertices: usize, edges: usize) {
        self.vreserve(vertices);
        self.ereserve(edges);
    }

    pub fn vreserved(&self) -> usize {
        self.vstorage.reserved()
    }

    pub fn ereserved(&self) -> usize {
        self.estorage.reserved()
    }

    pub fn min_id(&self) -> u64 {
        Self::ID_BIAS
    }

    pub fn contains_vertex(&self, vertex: VertexId) -> bool {
        self.vstorage.contains(vertex.int_id())
    }

    pub fn contains_edge(&self, edge: EdgeId) -> bool {
        self.estorage.contains(edge.int_id())
    }

    pub fn master(&self) -> &M {
        &self.master
    }

    pub(crate) fn master_mut(&mut self) -> &mut M {
        &mut self.master
    }

    pub fn edge_data(&self, edge: EdgeId) -> &M::EdgeData {
        &self.edge(edge).data
    }

    pub(crate) fn get_edge_data(&self, edge: EdgeId) -> Option<&M::EdgeData> {
        self.estorage.get(edge.int_id()).map(|entry| &entry.data)
    }

    pub(crate) fn get_edge_data_with_conjugate(
        &self,
        edge: EdgeId,
    ) -> Option<(&M::EdgeData, EdgeId)> {
        self.estorage
            .get(edge.int_id())
            .map(|entry| (&entry.data, entry.conjugate))
    }

    pub fn edge_data_mut(&mut self, edge: EdgeId) -> &mut M::EdgeData {
        &mut self.edge_mut(edge).data
    }

    pub fn vertex_data(&self, vertex: VertexId) -> &M::VertexData {
        &self.vertex(vertex).data
    }

    pub fn vertex_data_mut(&mut self, vertex: VertexId) -> &mut M::VertexData {
        &mut self.vertex_mut(vertex).data
    }

    pub fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.vertex(vertex).outgoing_edges.size()
    }

    pub fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.cvertex(vertex).outgoing_edges.size()
    }

    pub fn outgoing_edges(&self, vertex: VertexId) -> ConjugateIterator<'_, M> {
        ConjugateIterator {
            edges: self.vertex(vertex).outgoing_edges.iter(),
            graph: self,
            conjugate: false,
        }
    }

    pub fn incoming_edges(&self, vertex: VertexId) -> ConjugateIterator<'_, M> {
        ConjugateIterator {
            edges: self.cvertex(vertex).outgoing_edges.iter(),
            graph: self,
            conjugate: true,
        }
    }

    pub fn get_edges_between(&self, start: VertexId, end: VertexId) -> Vec<EdgeId> {
        self.outgoing_edges(start)
            .filter(|&edge| self.edge_end(edge) == end)
            .collect()
    }

    pub fn related_vertices(&self, first: VertexId, second: VertexId) -> bool {
        first == second || first == self.conjugate_vertex(second)
    }

    pub fn edge_start(&self, edge: EdgeId) -> VertexId {
        self.conjugate_vertex(self.edge_end(self.conjugate_edge(edge)))
    }

    pub fn edge_end(&self, edge: EdgeId) -> VertexId {
        self.edge(edge).end
    }

    pub fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        self.vertex(vertex).conjugate
    }

    pub fn conjugate_edge(&self, edge: EdgeId) -> EdgeId {
        self.edge(edge).conjugate
    }

    pub fn edge_length(&self, edge: EdgeId) -> usize {
        self.master.edge_length(self.edge_data(edge))
    }

    pub fn vertex_length(&self, vertex: VertexId) -> usize {
        self.master.vertex_length(self.vertex_data(vertex))
    }

    pub fn incident_edges(&self, vertex: VertexId) -> Vec<EdgeId> {
        self.incoming_edges(vertex)
            .chain(self.outgoing_edges(vertex))
            .collect()
    }

    pub fn get_unique_outgoing_edge(&self, vertex: VertexId) -> EdgeId {
        debug_assert!(self.check_unique_outgoing_edge(vertex));
        self.outgoing_edges(vertex)
            .next()
            .expect("no outgoing edge")
    }

    pub fn check_unique_outgoing_edge(&self, vertex: VertexId) -> bool {
        self.outgoing_edge_count(vertex) == 1
    }

    pub fn check_unique_incoming_edge(&self, vertex: VertexId) -> bool {
        self.incoming_edge_count(vertex) == 1
    }

    pub fn get_unique_incoming_edge(&self, vertex: VertexId) -> EdgeId {
        debug_assert!(self.check_unique_incoming_edge(vertex));
        self.incoming_edges(vertex)
            .next()
            .expect("no incoming edge")
    }

    pub fn is_dead_end(&self, vertex: VertexId) -> bool {
        self.outgoing_edge_count(vertex) == 0
    }

    pub fn is_dead_start(&self, vertex: VertexId) -> bool {
        self.incoming_edge_count(vertex) == 0
    }

    pub fn can_compress_vertex(&self, vertex: VertexId) -> bool {
        self.outgoing_edge_count(vertex) == 1
            && self.incoming_edge_count(vertex) == 1
            && self.get_unique_outgoing_edge(vertex) != self.get_unique_incoming_edge(vertex)
            && self.additional_compress_condition(vertex)
    }

    pub fn edge_str(&self, edge: EdgeId) -> String {
        format!("{edge} ({})", self.edge_length(edge))
    }

    pub fn vertex_str(&self, vertex: VertexId) -> String {
        vertex.to_string()
    }

    pub fn detailed_vertex_str(&self, vertex: VertexId) -> String {
        format!(
            "{};Incoming edges {}; Outgoing edges {};",
            self.vertex_str(vertex),
            self.edges_str(self.incoming_edges(vertex)),
            self.edges_str(self.outgoing_edges(vertex)),
        )
    }

    pub fn detailed_path_str(&self, path: &[EdgeId]) -> String {
        let mut result = format!(
            "Path: Vertex {} | ",
            self.detailed_vertex_str(self.edge_start(path[0]))
        );
        for &edge in path {
            write!(
                result,
                "Edge {} | Vertex {} | ",
                self.edge_str(edge),
                self.detailed_vertex_str(self.edge_end(edge))
            )
            .expect("writing to String cannot fail");
        }
        result
    }

    pub fn edges_str(&self, edges: impl IntoIterator<Item = EdgeId>) -> String {
        let mut result = String::new();
        let mut delimiter = "";
        for edge in edges {
            result.push_str(delimiter);
            result.push_str(&self.edge_str(edge));
            delimiter = ", ";
        }
        result
    }

    // These are also used by the construction helper when importing a graph.
    pub fn set_edge_end(&mut self, edge: EdgeId, end: VertexId) {
        self.edge_mut(edge).end = end;
    }

    pub fn add_outgoing_edge(&mut self, vertex: VertexId, edge: EdgeId) {
        self.vertex_mut(vertex).add_outgoing_edge(edge);
    }

    pub fn remove_outgoing_edge(&mut self, vertex: VertexId, edge: EdgeId) -> bool {
        self.vertex_mut(vertex).remove_outgoing_edge(edge)
    }
}

impl<M: DataMaster> DirectedGraph for GraphCore<M> {
    type EdgeId = EdgeId;
    type VertexId = VertexId;

    fn out_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.outgoing_edges(vertex)
    }

    fn in_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.incoming_edges(vertex)
    }

    fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.outgoing_edge_count(vertex)
    }

    fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.incoming_edge_count(vertex)
    }

    fn edge_start(&self, edge: EdgeId) -> VertexId {
        self.edge_start(edge)
    }

    fn edge_end(&self, edge: EdgeId) -> VertexId {
        self.edge_end(edge)
    }
}
