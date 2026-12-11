// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeMap, BTreeSet},
    io,
};

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph},
    paths::{
        bidirectional_path::{BidirectionalPath, Gap},
        bidirectional_path_container::PathContainer,
    },
};

use super::vertex_resolver::{LinkMap, VertexResults, VertexState};

#[derive(Default)]
struct ScaffoldLinks {
    in_degrees: BTreeMap<EdgeId, usize>,
    out_degrees: BTreeMap<EdgeId, usize>,
    in_to_out: BTreeMap<EdgeId, EdgeId>,
    vertex_links: LinkMap,
}

pub struct PathExtractor<'g> {
    graph: &'g Graph,
}

impl<'g> PathExtractor<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self { graph }
    }

    pub fn extract_paths(
        &self,
        paths: &mut PathContainer,
        results: &VertexResults,
    ) -> io::Result<()> {
        const DEFAULT_GAP: i32 = 500;
        let graph = self.graph;
        let links = self.get_scaffold_links(results);
        for (&edge, &degree) in links.in_degrees.iter().chain(&links.out_degrees) {
            if degree >= 2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("edge {edge} has {degree} path connections in one direction"),
                ));
            }
        }

        let core = graph.view().core();
        let mut visited = BTreeSet::new();
        let mut visited_twice = 0;
        let mut total_path_overlap = 0;
        for &first in links.out_degrees.keys() {
            if links.in_degrees.contains_key(&first) || visited.contains(&first) {
                continue;
            }

            let path = paths.create(core, BidirectionalPath::from_edge(core, first));
            let mut current = first;
            visited.extend([current, graph.conjugate_edge(current)]);
            while let Some(&next) = links.in_to_out.get(&current) {
                if visited.contains(&next) {
                    visited_twice += 1;
                    break;
                }

                let gap = if is_graph_link(current, next, &links.vertex_links) {
                    total_path_overlap +=
                        graph.vertex_data(graph.edge_start(next)).overlap() as usize;
                    Gap::default()
                } else {
                    Gap::new(DEFAULT_GAP)
                };
                path.push_back(core, next, gap);
                visited.extend([next, graph.conjugate_edge(next)]);
                current = next;
            }
        }

        for edge in graph.canonical_edges() {
            if !visited.contains(&edge) {
                paths.create(core, BidirectionalPath::from_edge(core, edge));
                visited.extend([edge, graph.conjugate_edge(edge)]);
            }
        }
        let total_size: usize = paths.iter().map(|(path, _)| path.size()).sum();
        let total_length: usize = paths.iter().map(|(path, _)| path.length()).sum();
        eprintln!("Total path size: {total_size}");
        eprintln!("Total path length: {total_length}");
        eprintln!("Total path overlap: {total_path_overlap}");
        eprintln!("Edges visited by several paths: {visited_twice}");
        Ok(())
    }

    fn get_scaffold_links(&self, results: &VertexResults) -> ScaffoldLinks {
        eprintln!("Extracting paths");
        let graph = self.graph;
        let mut links = ScaffoldLinks::default();
        let mut total_resolved_overlap = 0;
        let mut unsupported_links = 0;
        let mut supported_links = 0;

        for (&vertex, result) in &results.vertex_to_result {
            if graph.is_complex(vertex) {
                for &id in graph.links(vertex) {
                    let (incoming, outgoing) = graph.link(id).link;
                    links
                        .vertex_links
                        .entry(incoming)
                        .or_default()
                        .insert(outgoing);
                }
            } else {
                for incoming in graph.incoming_edges(vertex) {
                    links
                        .vertex_links
                        .entry(incoming)
                        .or_default()
                        .extend(graph.outgoing_edges(vertex));
                }
            }
            if matches!(
                result.state,
                VertexState::Completely | VertexState::Partially
            ) {
                for (&incoming, &outgoing) in &result.supported_pairs {
                    if links.in_to_out.contains_key(&incoming) {
                        continue;
                    }
                    if is_graph_link(incoming, outgoing, &links.vertex_links) {
                        total_resolved_overlap += graph.vertex_data(vertex).overlap() as usize;
                        supported_links += 1;
                    } else {
                        unsupported_links += 1;
                    }
                    links.in_to_out.insert(incoming, outgoing);
                    *links.in_degrees.entry(outgoing).or_default() += 1;
                    *links.out_degrees.entry(incoming).or_default() += 1;
                }
            }
        }

        let total_edges = graph.canonical_edges().count();
        let total_length: usize = graph
            .canonical_edges()
            .map(|edge| graph.edge_length(edge))
            .sum();
        eprintln!("Total graph size: {total_edges}");
        eprintln!("Total graph length: {total_length}");
        eprintln!("Links not supported by graph: {unsupported_links}");
        eprintln!("Links supported by graph: {supported_links}");
        eprintln!("Total resolved overlap: {total_resolved_overlap}");
        links
    }
}

fn is_graph_link(first: EdgeId, second: EdgeId, links: &LinkMap) -> bool {
    links
        .get(&first)
        .is_some_and(|targets| targets.contains(&second))
}
