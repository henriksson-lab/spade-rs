// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::sequence::sequence::Sequence;
use crate::common::sequence::sequence_tools::edit_distance;

pub fn is_path_region_correct(region: (usize, usize), path_size: usize) -> bool {
    region.0 < path_size && region.1 < path_size
}

pub fn get_sequence_of_path_region(
    graph: &PositionGraph,
    k_value: usize,
    path: &[EdgeId],
    region: (usize, usize),
) -> Sequence {
    assert!(is_path_region_correct(region, path.len()));

    let (start, end) = region;
    if start > end {
        return Sequence::default();
    }
    let mut sequence = graph.edge_data(path[start]).nucls().clone();
    for &edge in &path[start + 1..=end] {
        let suffix = graph.edge_data(edge).nucls().subseq_from(k_value);
        sequence = &sequence + &suffix;
    }
    sequence
}

pub fn get_sequence_by_path(graph: &PositionGraph, k_value: usize, path: &[EdgeId]) -> Sequence {
    if path.is_empty() {
        return Sequence::default();
    }
    get_sequence_of_path_region(graph, k_value, path, (0, path.len() - 1))
}

pub fn alignment_of_sequences_by_parts(seq1: &Sequence, seq2: &Sequence) -> usize {
    const MAX_LENGTH: usize = 10_000;
    if seq1.size().min(seq2.size()) > MAX_LENGTH {
        let shrink1 = MAX_LENGTH;
        let num_full_iter = seq1.size() / shrink1;
        let shrink2 = ((shrink1 as f64 / seq1.size() as f64) * seq2.size() as f64) as usize;
        let mut distance = 0;
        for i in 0..num_full_iter {
            let part1 = seq1.subseq(shrink1 * i, shrink1 * (i + 1));
            let part2 = seq2.subseq(shrink2 * i, shrink2 * (i + 1));
            distance += edit_distance(&part1, &part2);
        }

        if seq1.size() % shrink1 != 0 {
            let part1 = seq1.subseq_from(shrink1 * num_full_iter);
            let part2 = seq2.subseq_from(shrink2 * num_full_iter);
            distance += edit_distance(&part1, &part2);
        }
        return distance;
    }
    edit_distance(seq1, seq2)
}

pub fn rel_alignment_of_sequences(seq1: &Sequence, seq2: &Sequence) -> f64 {
    alignment_of_sequences_by_parts(seq1, seq2) as f64 / seq1.size().min(seq2.size()) as f64
}

pub fn relative_length_equality(len1: usize, len2: usize) -> f64 {
    len1.min(len2) as f64 / len1.max(len2) as f64
}
