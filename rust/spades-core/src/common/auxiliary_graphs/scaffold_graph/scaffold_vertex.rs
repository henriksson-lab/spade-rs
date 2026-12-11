// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::fmt;
use std::hash::{Hash, Hasher};

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    paths::{
        bidirectional_path::BidirectionalPath, bidirectional_path_container::PathKey,
        bidirectional_path_io::io_support::ScaffoldSequenceMaker,
    },
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ScaffoldVertexT {
    Edge,
    Path,
}

#[derive(Clone, Copy)]
pub struct EdgeIdVertex {
    edge: EdgeId,
}

impl EdgeIdVertex {
    pub fn new(edge: EdgeId) -> Self {
        Self { edge }
    }

    pub fn get(&self) -> EdgeId {
        self.edge
    }
}

#[derive(Clone)]
pub struct PathVertex {
    path: PathKey,
}

impl PathVertex {
    pub fn new(path: &BidirectionalPath) -> Self {
        Self {
            path: PathKey::from(path),
        }
    }

    pub fn get(&self) -> Option<BidirectionalPath> {
        self.path.upgrade()
    }

    fn path(&self) -> BidirectionalPath {
        self.get().expect("scaffold vertex path has been dropped")
    }
}

#[derive(Clone)]
pub enum InnerScaffoldVertex {
    Edge(EdgeIdVertex),
    Path(PathVertex),
}

#[derive(Clone, Default)]
pub struct ScaffoldVertex(Option<InnerScaffoldVertex>);

impl ScaffoldVertex {
    pub fn new(vertex: InnerScaffoldVertex) -> Self {
        Self(Some(vertex))
    }

    fn key(&self) -> Option<(ScaffoldVertexT, u64)> {
        self.0.as_ref().map(|vertex| match vertex {
            InnerScaffoldVertex::Edge(edge) => (ScaffoldVertexT::Edge, edge.get().int_id()),
            InnerScaffoldVertex::Path(path) => (ScaffoldVertexT::Path, path.path.id()),
        })
    }

    pub fn int_id(&self) -> u64 {
        self.key().expect("empty scaffold vertex").1
    }

    pub fn get_type(&self) -> ScaffoldVertexT {
        self.key().expect("empty scaffold vertex").0
    }

    pub fn get_length_from_graph(&self, graph: &Graph) -> usize {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => graph.edge_length(edge.get()),
            InnerScaffoldVertex::Path(path) => path.path().length(),
        }
    }

    pub fn get_coverage_from_graph(&self, graph: &Graph) -> f64 {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => graph.coverage(edge.get()),
            InnerScaffoldVertex::Path(path) => path.path().coverage(graph),
        }
    }

    pub fn get_conjugate_from_graph(&self, graph: &Graph) -> Self {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => Self::from(graph.conjugate_edge(edge.get())),
            InnerScaffoldVertex::Path(path) => Self::from(
                &path
                    .path()
                    .get_conj_path()
                    .expect("scaffold path has no live conjugate"),
            ),
        }
    }

    pub fn get_end_graph_vertex(&self, graph: &Graph) -> VertexId {
        graph.edge_end(self.get_last_edge())
    }

    pub fn get_start_graph_vertex(&self, graph: &Graph) -> VertexId {
        graph.edge_start(self.get_first_edge())
    }

    pub fn get_last_edge_with_predicate(
        &self,
        mut predicate: impl FnMut(EdgeId) -> bool,
    ) -> Option<EdgeId> {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => predicate(edge.get()).then_some(edge.get()),
            InnerScaffoldVertex::Path(path) => path.path().iter().rfind(|&edge| predicate(edge)),
        }
    }

    pub fn get_first_edge_with_predicate(
        &self,
        mut predicate: impl FnMut(EdgeId) -> bool,
    ) -> Option<EdgeId> {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => predicate(edge.get()).then_some(edge.get()),
            InnerScaffoldVertex::Path(path) => path.path().iter().find(|&edge| predicate(edge)),
        }
    }

    pub fn get_sequence(&self, graph: &Graph) -> Vec<u8> {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => graph.edge_nucls(edge.get()).str().into_bytes(),
            InnerScaffoldVertex::Path(path) => {
                ScaffoldSequenceMaker::new(graph).make_sequence(&path.path())
            }
        }
    }

    pub fn get_size(&self) -> usize {
        match self.inner() {
            InnerScaffoldVertex::Edge(_) => 1,
            InnerScaffoldVertex::Path(path) => path.path().size(),
        }
    }

    pub fn get_last_edge(&self) -> EdgeId {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => edge.get(),
            InnerScaffoldVertex::Path(path) => path.path().back(),
        }
    }

    pub fn get_first_edge(&self) -> EdgeId {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => edge.get(),
            InnerScaffoldVertex::Path(path) => path.path().front(),
        }
    }

    pub fn get_all_edges(&self) -> BTreeSet<EdgeId> {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => BTreeSet::from([edge.get()]),
            InnerScaffoldVertex::Path(path) => path.path().iter().collect(),
        }
    }

    pub fn str(&self, graph: &Graph) -> String {
        match self.inner() {
            InnerScaffoldVertex::Edge(edge) => graph.edge_str(edge.get()),
            InnerScaffoldVertex::Path(path) => path.path().str(graph),
        }
    }

    pub fn to_path(&self) -> Option<BidirectionalPath> {
        match self.inner() {
            InnerScaffoldVertex::Edge(_) => None,
            InnerScaffoldVertex::Path(path) => path.get(),
        }
    }

    pub fn get_inner_vertex(&self) -> Option<&InnerScaffoldVertex> {
        self.0.as_ref()
    }

    fn inner(&self) -> &InnerScaffoldVertex {
        self.get_inner_vertex().expect("empty scaffold vertex")
    }
}

impl From<EdgeId> for ScaffoldVertex {
    fn from(edge: EdgeId) -> Self {
        Self::new(InnerScaffoldVertex::Edge(EdgeIdVertex::new(edge)))
    }
}

impl From<&BidirectionalPath> for ScaffoldVertex {
    fn from(path: &BidirectionalPath) -> Self {
        Self::new(InnerScaffoldVertex::Path(PathVertex::new(path)))
    }
}

impl PartialEq for ScaffoldVertex {
    fn eq(&self, other: &Self) -> bool {
        self.key() == other.key()
    }
}

impl Eq for ScaffoldVertex {}

impl PartialOrd for ScaffoldVertex {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for ScaffoldVertex {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key().cmp(&other.key())
    }
}

impl Hash for ScaffoldVertex {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.key().map(|(_, id)| id).hash(state);
    }
}

impl fmt::Debug for ScaffoldVertex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("ScaffoldVertex").field(&self.key()).finish()
    }
}

pub struct EdgeGetter;

impl EdgeGetter {
    pub fn get_edge_from_scaffold_vertex(&self, vertex: &ScaffoldVertex) -> EdgeId {
        let InnerScaffoldVertex::Edge(edge) = vertex.inner() else {
            panic!("scaffold vertex describes a path")
        };
        edge.get()
    }
}
