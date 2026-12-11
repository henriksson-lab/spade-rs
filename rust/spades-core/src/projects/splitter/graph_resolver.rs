// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeMap, BTreeSet},
    io,
};

use crate::common::assembly_graph::{
    core::{
        debruijn_data::DeBruijnVertexData,
        graph::{EdgeId, Graph, LinkId, VertexId},
    },
    paths::bidirectional_path_container::PathContainer,
};

use super::vertex_resolver::{VertexResult, VertexResults, VertexState};

pub type LinkMap = BTreeMap<EdgeId, LinkId>;
pub type VertexMap = BTreeMap<VertexId, VertexId>;
pub type EdgeMap = BTreeMap<EdgeId, EdgeId>;

pub struct GraphResolverInfo {
    pub transformed_vertex_to_original: VertexMap,
    pub original_edge_to_transformed: EdgeMap,
}

pub struct GraphResolver;

impl GraphResolver {
    pub fn transform_graph(
        &self,
        graph: &mut Graph,
        paths: &PathContainer,
        results: &VertexResults,
    ) -> io::Result<GraphResolverInfo> {
        eprintln!("Transforming assembly graph");
        let transformed_vertex_to_original = self.split_vertices(graph, results)?;
        let original_edge_to_transformed = self.merge_paths(graph, paths);
        Ok(GraphResolverInfo {
            transformed_vertex_to_original,
            original_edge_to_transformed,
        })
    }

    fn split_vertices(&self, graph: &mut Graph, results: &VertexResults) -> io::Result<VertexMap> {
        let mut transformed = VertexMap::new();
        for (&vertex, result) in &results.vertex_to_result {
            if !matches!(
                result.state,
                VertexState::Completely | VertexState::Partially
            ) {
                continue;
            }

            let conjugate = graph.conjugate_vertex(vertex);
            let complex = graph.is_complex(vertex);
            let links = complex.then(|| self.get_link_map(graph, vertex, result));
            let invalid = if let Some(links) = &links {
                links.len() != result.supported_pairs.len()
            } else {
                result.supported_pairs.iter().any(|(&incoming, &outgoing)| {
                    graph.edge_end(incoming) != vertex || graph.edge_start(outgoing) != vertex
                })
            };
            if invalid {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "Some barcode-supported pairs do not have a GFA link",
                ));
            }

            let mut resolved_in = BTreeSet::new();
            let mut resolved_out = BTreeSet::new();
            for (&incoming, &outgoing) in &result.supported_pairs {
                let reverse = graph.conjugate_edge(incoming);
                let data = if let Some(links) = &links {
                    DeBruijnVertexData::from_links(vec![links[&incoming]])
                } else {
                    graph.vertex_data(vertex).clone()
                };
                let cdata = graph.conjugate_data(&data);
                let mut helper = graph.get_construction_helper();
                helper.delete_link(vertex, outgoing);
                helper.delete_link(conjugate, reverse);
                let split = helper.create_vertex_pair(data, cdata, VertexId::NONE, VertexId::NONE);
                helper.link_incoming_edge(split, incoming);
                helper.link_outgoing_edge(split, outgoing);
                transformed.insert(split, vertex);
                resolved_in.insert(incoming);
                resolved_out.insert(outgoing);
            }

            if result.state == VertexState::Partially
                || graph.incoming_edge_count(vertex) != 0
                || graph.outgoing_edge_count(vertex) != 0
            {
                let data = if complex {
                    let remaining = graph
                        .move_links(vertex)
                        .into_iter()
                        .filter(|&id| {
                            let (incoming, outgoing) = graph.link(id).link;
                            !resolved_in.contains(&incoming) && !resolved_out.contains(&outgoing)
                        })
                        .collect();
                    DeBruijnVertexData::from_links(remaining)
                } else {
                    graph.vertex_data(vertex).clone()
                };
                let cdata = graph.conjugate_data(&data);
                let incoming: Vec<_> = graph
                    .incoming_edges(vertex)
                    .map(|edge| (edge, graph.conjugate_edge(edge)))
                    .collect();
                let outgoing: Vec<_> = graph.outgoing_edges(vertex).collect();
                let mut helper = graph.get_construction_helper();
                let split = helper.create_vertex_pair(data, cdata, VertexId::NONE, VertexId::NONE);
                for (edge, reverse) in incoming {
                    helper.delete_link(conjugate, reverse);
                    helper.link_incoming_edge(split, edge);
                }
                for edge in outgoing {
                    helper.delete_link(vertex, edge);
                    helper.link_outgoing_edge(split, edge);
                }
            }
            graph.delete_vertex(vertex);
        }
        Ok(transformed)
    }

    fn merge_paths(&self, graph: &mut Graph, paths: &PathContainer) -> EdgeMap {
        let mut transformed = EdgeMap::new();
        for (path, _) in paths.iter() {
            if path.size() == 1 {
                transformed.insert(path.back(), path.back());
                continue;
            }

            let simple: Vec<_> = path.iter().collect();
            let corrected = graph.correct_merge_path(&simple);
            let overlaps = corrected
                .windows(2)
                .map(|pair| graph.link_length(graph.edge_start(pair[1]), pair[0], pair[1]) as u32)
                .collect();
            let merged = graph.merge_path(&simple, true, overlaps);
            for edge in simple {
                transformed.insert(edge, merged);
            }
        }
        transformed
    }

    fn get_link_map(&self, graph: &Graph, vertex: VertexId, result: &VertexResult) -> LinkMap {
        let mut link_map = LinkMap::new();
        for &id in graph.links(vertex) {
            let (incoming, outgoing) = graph.link(id).link;
            if result.supported_pairs.get(&incoming) == Some(&outgoing) {
                link_map.entry(incoming).or_insert(id);
            }
        }
        link_map
    }
}
