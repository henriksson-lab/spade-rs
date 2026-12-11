// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};

use super::{
    super::scaffold_graph::scaffold_vertex::ScaffoldVertex, contracted_graph::ContractedGraph,
};

pub type SimplePath = Vec<ScaffoldVertex>;

pub struct UnbranchingPathExtractor;

impl UnbranchingPathExtractor {
    pub fn extract_unbranching_paths(&self, graph: &ContractedGraph<'_>) -> Vec<SimplePath> {
        let mut edge_to_next = BTreeMap::new();
        let mut successors = BTreeSet::new();
        for vertex in graph.vertices() {
            if graph.get_out_degree(vertex) == 1 && graph.get_in_degree(vertex) == 1 {
                let incoming = graph
                    .incoming_edges(vertex)
                    .next()
                    .expect("one incoming edge");
                let outgoing = graph
                    .outgoing_edges(vertex)
                    .next()
                    .expect("one outgoing edge");
                if incoming != outgoing {
                    edge_to_next.insert(incoming.clone(), outgoing.clone());
                    successors.insert(outgoing.clone());
                }
            }
        }

        let starts = edge_to_next
            .keys()
            .filter(|edge| !successors.contains(*edge));
        let mut result = Vec::new();
        let mut visited = BTreeSet::new();
        // Walk starts first, then visit the remaining cycles once each.
        for start in starts.chain(edge_to_next.keys()) {
            if visited.contains(start) {
                continue;
            }
            let mut path = Vec::new();
            let mut current = Some(start);
            while let Some(edge) = current.filter(|&edge| visited.insert(edge.clone())) {
                path.push(edge.clone());
                current = edge_to_next.get(edge);
            }
            result.push(path);
        }
        result
    }
}
