// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;

use crate::common::{
    assembly_graph::{core::graph::Graph, paths::bidirectional_path::BidirectionalPath},
    barcode_index::barcode_info_extractor::FrameBarcodeIndexInfoExtractor,
};

use super::{
    scaffold_vertex::{ScaffoldVertex, ScaffoldVertexT},
    scaffold_vertex_index::{ScaffoldVertexIndex, SimpleScaffoldVertexIndex, SimpleVertexEntry},
};

pub trait TailThresholdGetter {
    fn get_tail_threshold(&self, graph: &Graph, vertex: &ScaffoldVertex) -> usize;
}

pub struct ConstTailThresholdGetter(pub usize);

impl TailThresholdGetter for ConstTailThresholdGetter {
    fn get_tail_threshold(&self, _: &Graph, _: &ScaffoldVertex) -> usize {
        self.0
    }
}

pub struct FractionTailThresholdGetter(pub f64);

impl TailThresholdGetter for FractionTailThresholdGetter {
    fn get_tail_threshold(&self, graph: &Graph, vertex: &ScaffoldVertex) -> usize {
        (vertex.get_length_from_graph(graph) as f64 * self.0) as usize
    }
}

pub struct ScaffoldVertexSimpleEntryExtractor<'a> {
    graph: &'a Graph,
    barcodes: &'a FrameBarcodeIndexInfoExtractor<'a>,
    tail_threshold: &'a dyn TailThresholdGetter,
    count_threshold: usize,
    length_threshold: usize,
}

impl<'a> ScaffoldVertexSimpleEntryExtractor<'a> {
    pub fn new(
        graph: &'a Graph,
        barcodes: &'a FrameBarcodeIndexInfoExtractor<'a>,
        tail_threshold: &'a dyn TailThresholdGetter,
        count_threshold: usize,
        length_threshold: usize,
    ) -> Self {
        Self {
            graph,
            barcodes,
            tail_threshold,
            count_threshold,
            length_threshold,
        }
    }

    pub fn extract_entry(&self, vertex: &ScaffoldVertex) -> SimpleVertexEntry {
        let tail = self.tail_threshold.get_tail_threshold(self.graph, vertex);
        match vertex.get_type() {
            ScaffoldVertexT::Edge => self
                .barcodes
                .get_barcodes_from_head(vertex.get_first_edge(), self.count_threshold, tail)
                .into_iter()
                .collect(),
            ScaffoldVertexT::Path => {
                self.extract_path_entry(&vertex.to_path().expect("scaffold path"), tail)
            }
        }
    }

    fn extract_path_entry(&self, path: &BidirectionalPath, tail: usize) -> SimpleVertexEntry {
        const GLOBAL_COUNT_THRESHOLD: usize = 5;
        let mut prefix = 0;
        let mut counts = BTreeMap::new();
        for edge in path.iter() {
            if prefix > tail {
                break;
            }
            let length = self.graph.edge_length(edge);
            if length >= self.length_threshold {
                for (id, count) in self.barcodes.get_barcodes_and_counts_from_head(
                    edge,
                    self.count_threshold,
                    tail - prefix,
                ) {
                    *counts.entry(id).or_insert(0) += count;
                }
            }
            prefix += length;
        }
        counts
            .into_iter()
            .filter_map(|(id, count)| (count >= GLOBAL_COUNT_THRESHOLD).then_some(id))
            .collect()
    }
}

pub struct ScaffoldVertexIndexBuilder<'g, F> {
    graph: &'g Graph,
    extract_entry: F,
}

impl<'g, E, F: Fn(&ScaffoldVertex) -> E> ScaffoldVertexIndexBuilder<'g, F> {
    pub fn new(graph: &'g Graph, extract_entry: F) -> Self {
        Self {
            graph,
            extract_entry,
        }
    }

    pub fn get_constructed_index(
        &self,
        vertices: impl IntoIterator<Item = ScaffoldVertex>,
    ) -> ScaffoldVertexIndex<E> {
        let mut index = ScaffoldVertexIndex::new();
        for vertex in vertices {
            let conjugate = vertex.get_conjugate_from_graph(self.graph);
            let entry = (self.extract_entry)(&vertex);
            index.insert_entry(vertex, conjugate, entry);
        }
        index
    }
}

pub struct SimpleScaffoldVertexIndexBuilderHelper;

impl SimpleScaffoldVertexIndexBuilderHelper {
    pub fn construct_scaffold_vertex_index(
        graph: &Graph,
        barcodes: &FrameBarcodeIndexInfoExtractor<'_>,
        tail: &dyn TailThresholdGetter,
        count_threshold: usize,
        length_threshold: usize,
        vertices: impl IntoIterator<Item = ScaffoldVertex>,
    ) -> SimpleScaffoldVertexIndex {
        let entries = ScaffoldVertexSimpleEntryExtractor::new(
            graph,
            barcodes,
            tail,
            count_threshold,
            length_threshold,
        );
        ScaffoldVertexIndexBuilder::new(graph, |vertex| entries.extract_entry(vertex))
            .get_constructed_index(vertices)
    }

    pub fn half_edge_scaffold_vertex_index(
        graph: &Graph,
        barcodes: &FrameBarcodeIndexInfoExtractor<'_>,
        count_threshold: usize,
        vertices: impl IntoIterator<Item = ScaffoldVertex>,
    ) -> SimpleScaffoldVertexIndex {
        Self::construct_scaffold_vertex_index(
            graph,
            barcodes,
            &FractionTailThresholdGetter(0.5),
            count_threshold,
            1000,
            vertices,
        )
    }

    pub fn tail_edge_scaffold_vertex_index(
        graph: &Graph,
        barcodes: &FrameBarcodeIndexInfoExtractor<'_>,
        count_threshold: usize,
        tail: usize,
        vertices: impl IntoIterator<Item = ScaffoldVertex>,
    ) -> SimpleScaffoldVertexIndex {
        Self::construct_scaffold_vertex_index(
            graph,
            barcodes,
            &ConstTailThresholdGetter(tail),
            count_threshold,
            1000,
            vertices,
        )
    }
}
