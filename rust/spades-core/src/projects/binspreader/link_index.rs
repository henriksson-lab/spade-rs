// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cmp::Ordering,
    fs::File,
    io::{self, BufWriter, Write},
    ops::{Deref, DerefMut},
    path::Path,
};

use crate::common::{
    adt::{
        flat_set::{FlatSet, NaturalOrder},
        small_pod_vector::SmallPodVector,
    },
    assembly_graph::core::graph::{EdgeId, Graph},
    io::utils::id_mapper::IdMapper,
};

use super::{format_number, id_map::IdMap};

#[derive(Clone, Copy, Debug, Default)]
pub struct EdgeWithWeight {
    pub e: EdgeId,
    pub w: f64,
}

impl PartialEq for EdgeWithWeight {
    fn eq(&self, rhs: &Self) -> bool {
        self.e == rhs.e
    }
}

impl Eq for EdgeWithWeight {}

impl Ord for EdgeWithWeight {
    fn cmp(&self, rhs: &Self) -> Ordering {
        self.e.cmp(&rhs.e)
    }
}

impl PartialOrd for EdgeWithWeight {
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        Some(self.cmp(rhs))
    }
}

pub type EdgeLinks = FlatSet<EdgeWithWeight, NaturalOrder, SmallPodVector<EdgeWithWeight>>;

pub struct LinkIndex<'a> {
    graph: &'a Graph,
    data: IdMap<EdgeLinks, EdgeId>,
}

impl<'a> LinkIndex<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self {
            graph,
            data: IdMap::new(graph.max_eid() as usize),
        }
    }

    pub fn add(&mut self, first: EdgeId, second: EdgeId, weight: f64) {
        self.data[first].insert(EdgeWithWeight {
            e: second,
            w: weight,
        });
        self.data[second].insert(EdgeWithWeight {
            e: first,
            w: weight,
        });
    }

    pub fn increment(&mut self, first: EdgeId, second: EdgeId, weight: f64) {
        if let Some(link) = self.data.at_mut(first).find_mut(&EdgeWithWeight {
            e: second,
            w: weight,
        }) {
            link.w += weight;
            let reverse = self
                .data
                .at_mut(second)
                .find_mut(&EdgeWithWeight {
                    e: first,
                    w: weight,
                })
                .expect("reverse link exists");
            reverse.w += weight;
        } else {
            self.add(first, second, weight);
        }
    }

    pub fn links(&self, edge: EdgeId) -> &EdgeLinks {
        self.data.at(edge)
    }

    pub(super) fn data(&self) -> &IdMap<EdgeLinks, EdgeId> {
        &self.data
    }

    pub fn iter(&self) -> impl Iterator<Item = (EdgeId, &EdgeLinks)> {
        self.data.iter()
    }

    pub fn dump(&self, output_path: &Path, names: &IdMapper<String>) -> io::Result<()> {
        let graph = self.graph;
        let mut output = BufWriter::new(File::create(output_path)?);
        writeln!(
            output,
            "FirstId\tSecondId\tWeight\tFirstLength\tFirstCov\tSecondLength\tSecondCov"
        )?;
        for (edge, links) in self.iter() {
            for link in links.iter() {
                let other = link.e;
                let k = graph.k() as usize;
                writeln!(
                    output,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    names[edge.int_id() as usize],
                    names[other.int_id() as usize],
                    format_number(link.w, 6),
                    (graph.edge_length(edge) + k).wrapping_sub(1),
                    format_number(graph.coverage(edge), 6),
                    (graph.edge_length(other) + k).wrapping_sub(1),
                    format_number(graph.coverage(other), 6),
                )?;
            }
        }
        output.flush()
    }
}

pub struct GraphLinkIndex<'a>(LinkIndex<'a>);

impl<'a> GraphLinkIndex<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        let mut index = Self(LinkIndex::new(graph));
        index.init(graph);
        index
    }

    pub fn init(&mut self, graph: &Graph) {
        for edge in graph.canonical_edges() {
            for other in graph.outgoing_edges(graph.edge_end(edge)) {
                self.add(edge, other, 1.0);
            }
            for other in graph.incoming_edges(graph.edge_start(edge)) {
                self.add(edge, other, 1.0);
            }
        }
    }

    pub fn add(&mut self, first: EdgeId, second: EdgeId, weight: f64) {
        let graph = self.0.graph;
        self.0.add(first, second, weight);
        let conjugate = graph.conjugate_edge(first);
        if first != conjugate {
            self.0.add(conjugate, graph.conjugate_edge(second), 1.0);
        }
    }
}

impl<'a> Deref for GraphLinkIndex<'a> {
    type Target = LinkIndex<'a>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for GraphLinkIndex<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
