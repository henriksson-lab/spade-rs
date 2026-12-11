// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeSet, VecDeque};

use crate::common::{
    auxiliary_graphs::scaffold_graph::{
        scaffold_graph::{ScaffoldEdge, ScaffoldGraph},
        scaffold_vertex::ScaffoldVertex,
        scaffold_vertex_index::SimpleScaffoldVertexIndexInfoExtractor,
    },
    math::xmath,
};

pub struct NormalizedBarcodeScoreFunction {
    barcodes: SimpleScaffoldVertexIndexInfoExtractor,
}

impl NormalizedBarcodeScoreFunction {
    pub fn new(barcodes: SimpleScaffoldVertexIndexInfoExtractor) -> Self {
        Self { barcodes }
    }

    pub fn get_score(&self, edge: &ScaffoldEdge) -> f64 {
        let first = edge.get_start();
        let second = edge.get_end();
        let size = self
            .barcodes
            .get_tail_size(first)
            .min(self.barcodes.get_head_size(second));
        if size == 0 {
            return 0.0;
        }
        let score = self.barcodes.get_intersection_size(first, second) as f64 / size as f64;
        assert!(xmath::ge(1.0, score));
        score
    }
}

pub struct TrivialBarcodeScoreFunction {
    barcodes: SimpleScaffoldVertexIndexInfoExtractor,
}

impl TrivialBarcodeScoreFunction {
    pub fn new(barcodes: SimpleScaffoldVertexIndexInfoExtractor) -> Self {
        Self { barcodes }
    }

    pub fn get_score(&self, edge: &ScaffoldEdge) -> f64 {
        self.barcodes
            .get_intersection_size(edge.get_start(), edge.get_end()) as f64
    }
}

pub struct TransitiveEdgesPredicate<'a, 'g> {
    scaffold_graph: &'a ScaffoldGraph<'g>,
    distance_threshold: usize,
}

impl<'a, 'g> TransitiveEdgesPredicate<'a, 'g> {
    pub fn new(scaffold_graph: &'a ScaffoldGraph<'g>, distance_threshold: usize) -> Self {
        Self {
            scaffold_graph,
            distance_threshold,
        }
    }

    pub fn check(&self, edge: &ScaffoldEdge) -> bool {
        let searcher = SimpleSearcher::new(self.scaffold_graph, self.distance_threshold);
        !searcher
            .get_reachable_vertices(edge.get_start(), edge)
            .contains(edge.get_end())
    }
}

pub struct SimpleSearcher<'a, 'g> {
    graph: &'a ScaffoldGraph<'g>,
    distance_threshold: usize,
}

impl<'a, 'g> SimpleSearcher<'a, 'g> {
    pub fn new(graph: &'a ScaffoldGraph<'g>, distance_threshold: usize) -> Self {
        Self {
            graph,
            distance_threshold,
        }
    }

    pub fn get_reachable_vertices(
        &self,
        start: &ScaffoldVertex,
        restricted: &ScaffoldEdge,
    ) -> Vec<ScaffoldVertex> {
        let mut result = Vec::new();
        let mut queue = VecDeque::from([(start.clone(), 0)]);
        let mut visited = BTreeSet::from([
            start.clone(),
            self.graph.conjugate_vertex(start),
            self.graph.conjugate_vertex(restricted.get_end()),
        ]);
        while let Some((vertex, distance)) = queue.pop_front() {
            if distance <= self.distance_threshold {
                self.process_vertex(&mut queue, &vertex, distance, &mut visited, restricted);
                result.push(vertex);
            }
        }
        result
    }

    fn process_vertex(
        &self,
        queue: &mut VecDeque<(ScaffoldVertex, usize)>,
        vertex: &ScaffoldVertex,
        distance: usize,
        visited: &mut BTreeSet<ScaffoldVertex>,
        restricted: &ScaffoldEdge,
    ) {
        for edge in self.graph.outgoing_edges(vertex) {
            if !are_equal(edge, restricted) && visited.insert(edge.get_end().clone()) {
                queue.push_back((edge.get_end().clone(), distance + 1));
            }
        }
    }
}

fn are_equal(first: &ScaffoldEdge, second: &ScaffoldEdge) -> bool {
    first.get_start() == second.get_start() && first.get_end() == second.get_end()
}
