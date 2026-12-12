// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::core::basic_graph_stats::cumulative_length;
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::{Graph, GraphView};
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore, VertexId};
use crate::common::sequence::sequence::Sequence;
use crate::common::sequence::sequence_tools::merge_overlapping_sequences;

use super::mapping_path::Path;
use super::path_processor::{PathProcessor, PathStorageCallback, process_paths};

type CoreGraph = GraphCore<DeBruijnDataMaster>;

pub fn get_common_paths_end(
    graph: &CoreGraph,
    first: EdgeId,
    second: EdgeId,
    min_distance: usize,
    max_distance: usize,
    distance: impl Fn(VertexId) -> Option<usize>,
) -> Vec<EdgeId> {
    let first_length = graph.edge_length(first);
    assert!(min_distance >= first_length && max_distance >= first_length);
    let limit = max_distance - first_length;
    let mut vertex = graph.edge_start(second);
    let Some(mut remaining) = distance(vertex).filter(|&value| value <= limit) else {
        return Vec::new();
    };
    let mut suffix = Vec::new();
    let mut suffix_length: usize = 0;
    let mut visited = BTreeSet::new();
    while remaining > 0 && visited.insert((vertex, remaining)) {
        let mut candidates = graph.incoming_edges(vertex).filter(|&edge| {
            distance(graph.edge_start(edge)).is_some_and(|distance| {
                suffix_length
                    .wrapping_add(graph.edge_length(edge))
                    .wrapping_add(distance)
                    <= limit
            })
        });
        let Some(previous) = candidates.next() else {
            return suffix;
        };
        if candidates.next().is_some() {
            break;
        }

        let length = graph.edge_length(previous);
        suffix_length += length;
        assert!(remaining >= length);
        remaining -= length;
        vertex = graph.edge_start(previous);
        suffix.push(previous);
    }
    suffix.reverse();
    suffix
}

pub fn get_all_paths_between_edges(
    graph: &CoreGraph,
    first: EdgeId,
    second: EdgeId,
    min_distance: usize,
    max_distance: usize,
) -> Vec<Vec<EdgeId>> {
    let mut callback = PathStorageCallback::new(graph);
    process_paths(
        graph,
        min_distance,
        max_distance,
        graph.edge_end(first),
        graph.edge_start(second),
        &mut callback,
        usize::MAX,
    );
    callback.paths().to_vec()
}

pub(crate) fn has_path_between_edges(
    graph: &CoreGraph,
    first: EdgeId,
    second: EdgeId,
    min_distance: usize,
    max_distance: usize,
) -> bool {
    PathProcessor::new(
        graph,
        graph.edge_end(first),
        max_distance,
        PathProcessor::MAX_DIJKSTRA_VERTICES,
    )
    .has_path(graph.edge_start(second), min_distance, max_distance)
}

pub fn get_all_paths_quantity(
    graph: &CoreGraph,
    first: EdgeId,
    second: EdgeId,
    distance: f64,
    insert_size_variance: f64,
) -> usize {
    let between_edges = (distance as usize).wrapping_sub(graph.edge_length(first));
    let variance = insert_size_variance as usize;
    get_all_paths_between_edges(
        graph,
        first,
        second,
        between_edges.wrapping_sub(variance),
        between_edges.wrapping_add(variance),
    )
    .len()
}

pub fn merge_sequences(graph: &Graph, path: &[EdgeId]) -> Sequence {
    merge_sequences_view(graph.view(), path)
}

pub fn merge_sequences_view(graph: GraphView<'_>, path: &[EdgeId]) -> Sequence {
    let Some(&first) = path.first() else {
        return Sequence::default();
    };
    let mut sequences = Vec::with_capacity(path.len());
    let mut overlaps = Vec::with_capacity(path.len() - 1);
    sequences.push(graph.edge_nucls(first).clone());
    for adjacent in path.windows(2) {
        let (previous, next) = (adjacent[0], adjacent[1]);
        let vertex = graph.edge_start(next);
        assert_eq!(vertex, graph.edge_end(previous));
        overlaps.push(graph.link_length(vertex, previous, next) as u32);
        sequences.push(graph.edge_nucls(next).clone());
    }
    merge_overlapping_sequences(&sequences, &overlaps, false)
}

pub fn path_sequence(graph: &Graph, path: &Path<EdgeId>) -> Sequence {
    path_sequence_view(graph.view(), path)
}

pub fn path_sequence_view(graph: GraphView<'_>, path: &Path<EdgeId>) -> Sequence {
    let Some(&last) = path.sequence().last() else {
        return Sequence::default();
    };
    let sequence = merge_sequences_view(graph, path.sequence());
    let end = sequence.size() - graph.edge_length(last) + path.end_pos();
    sequence.subseq(path.start_pos(), end)
}

pub fn path_length(graph: &Graph, path: &Path<EdgeId>) -> usize {
    let Some(&last) = path.sequence().last() else {
        return 0;
    };
    cumulative_length(graph, path.sequence())
        .wrapping_sub(path.start_pos())
        .wrapping_sub(graph.edge_length(last).wrapping_sub(path.end_pos()))
}
