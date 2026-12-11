// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::Arc;

use crate::common::{
    alignment::{
        kmer_mapper::KmerMapper,
        sequence_mapper::{MappingPathFixer, check_contiguous},
        sequence_mapper_fwd::SequenceMapper,
    },
    assembly_graph::{
        core::graph::{EdgeId, Graph, GraphView},
        paths::{
            path_finders::UniquePathFinder,
            path_utils::{merge_sequences, path_sequence_view},
        },
    },
    io::reads::modifying_reader_wrapper::SequenceModifier,
    sequence::sequence::Sequence,
};

pub struct TipsProjector<'a> {
    graph: &'a Graph,
    mapper: &'a KmerMapper,
    path_finder: UniquePathFinder,
}

impl<'a> TipsProjector<'a> {
    pub fn new(graph: &'a Graph, mapper: &'a KmerMapper) -> Self {
        Self {
            graph,
            mapper,
            path_finder: UniquePathFinder,
        }
    }

    fn unique_alternative_edge(&self, tip: EdgeId, outgoing_tip: bool) -> Option<EdgeId> {
        let mut edges = if outgoing_tip {
            self.graph.outgoing_edges(self.graph.edge_start(tip))
        } else {
            self.graph.incoming_edges(self.graph.edge_end(tip))
        }
        .filter(|&edge| edge != tip);
        let first = edges.next()?;
        edges.next().is_none().then_some(first)
    }

    fn unique_alternative_path(&self, tip: EdgeId, outgoing_tip: bool) -> Vec<EdgeId> {
        let Some(edge) = self.unique_alternative_edge(tip, outgoing_tip) else {
            return Vec::new();
        };
        if outgoing_tip {
            self.path_finder.unique_path_forward(self.graph, edge)
        } else {
            self.path_finder.unique_path_backward(self.graph, edge)
        }
    }

    fn align_and_project(&self, tip: &Sequence, alternative: &Sequence, outgoing_tip: bool) {
        let length = tip.size().min(alternative.size());
        if outgoing_tip {
            self.mapper
                .remap_kmers(&tip.first(length), &alternative.first(length));
        } else {
            self.mapper
                .remap_kmers(&tip.last(length), &alternative.last(length));
        }
    }

    pub fn project_tip(&self, tip: EdgeId) {
        let outgoing_tip = self.graph.outgoing_edge_count(self.graph.edge_end(tip)) == 0;
        let alternative_path = self.unique_alternative_path(tip, outgoing_tip);
        if !alternative_path.is_empty() {
            let tip_sequence = self.graph.edge_nucls(tip);
            let alternative_sequence = merge_sequences(self.graph, &alternative_path);
            self.align_and_project(tip_sequence, &alternative_sequence, outgoing_tip);
            self.align_and_project(
                &tip_sequence.reverse_complement(),
                &alternative_sequence.reverse_complement(),
                !outgoing_tip,
            );
        }
    }
}

pub struct GraphReadCorrector<'g, M> {
    graph: GraphView<'g>,
    mapper: M,
    path_fixer: MappingPathFixer<'g>,
}

impl<'g, M> GraphReadCorrector<'g, M> {
    pub fn new(graph: GraphView<'g>, mapper: M) -> Self {
        Self {
            graph,
            mapper,
            path_fixer: MappingPathFixer::new(graph.core()),
        }
    }
}

impl<M: SequenceMapper + Send> SequenceModifier for GraphReadCorrector<'_, M> {
    fn modify(&self, sequence: &Sequence) -> Sequence {
        let mapping = self.mapper.map_sequence(sequence, false);
        let k = self.graph.k() as usize;
        if mapping.empty()
            || sequence.size() <= k
            || mapping.mapping_at(0).initial_range.start_pos != 0
            || mapping.mapping_at(mapping.size() - 1).initial_range.end_pos != sequence.size() - k
        {
            return sequence.clone();
        }

        let path = self
            .path_fixer
            .try_fix_path(&mapping.path(), MappingPathFixer::LENGTH_BOUND_DEFAULT);
        if check_contiguous(self.graph.core(), path.sequence()) {
            path_sequence_view(self.graph, &path)
        } else {
            sequence.clone()
        }
    }
}

pub fn graph_read_corrector_instance<M>(
    graph: GraphView<'_>,
    mapper: M,
) -> Arc<GraphReadCorrector<'_, M>> {
    Arc::new(GraphReadCorrector::new(graph, mapper))
}
