// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeSet, HashSet},
    fs::File,
    io::{self, BufWriter, Write},
    path::PathBuf,
};

use crate::common::assembly_graph::{
    core::graph::Graph, dijkstra::dijkstra_helper::create_dilation_dijkstra,
};

use super::{
    alpha_assigner::{AlphaAssigner, AlphaAssignment, CorrectionAssigner},
    binning::{Binning, EdgeLabels, LabelInitializer, LabelProbabilities, SoftBinsAssignment},
    binning_refiner::BinningRefiner,
    format_number,
    labels_propagation::LabelsPropagation,
    link_index::LinkIndex,
};

pub struct AlphaPropagator<'a, 'g> {
    graph: &'g Graph,
    links: &'a LinkIndex<'g>,
    metaalpha: f64,
    eps: f64,
    niter: usize,
    length_threshold: usize,
    distance_bound: usize,
    debug_path: PathBuf,
    threads: usize,
}

impl<'a, 'g> AlphaPropagator<'a, 'g> {
    pub fn new(
        graph: &'g Graph,
        links: &'a LinkIndex<'g>,
        metaalpha: f64,
        eps: f64,
        niter: usize,
        length_threshold: usize,
        distance_bound: usize,
        debug_path: PathBuf,
        threads: usize,
    ) -> Self {
        Self {
            graph,
            links,
            metaalpha,
            eps,
            niter,
            length_threshold,
            distance_bound,
            debug_path,
            threads,
        }
    }

    pub fn get_alpha_mask(&self, binning: &Binning<'_>) -> io::Result<AlphaAssignment> {
        let graph = self.graph;
        let mut result = AlphaAssignment::new(graph.max_eid() as usize);
        let origin_state =
            LabelInitializer::new(graph, self.length_threshold, false).init_labels(binning);
        let distance_state = self.construct_binning_mask(&origin_state);
        let correction_alpha =
            CorrectionAssigner::new(graph, self.metaalpha).get_alpha_assignment(&distance_state);
        let refiner = LabelsPropagation::new(
            graph,
            self.links,
            correction_alpha.clone(),
            BTreeSet::new(),
            self.eps,
            self.niter,
            self.threads,
        );
        eprintln!("Launching propagation refiner");
        let refined_distance_coeffs = refiner.refine_binning(&distance_state);
        for (_, labels) in refined_distance_coeffs.iter() {
            let probabilities = &labels.labels_probabilities;
            assert_eq!(probabilities.size(), 2);
            let weight = probabilities.get(1);
            result.emplace(labels.e, weight);
            result.emplace(graph.conjugate_edge(labels.e), weight);
        }

        let mut output = BufWriter::new(File::create(&self.debug_path)?);
        writeln!(
            output,
            "Id\tBinned\tLength\tInitial alpha\tDistance coeff\tFinal alpha"
        )?;
        for edge in graph.canonical_edges() {
            let initial = correction_alpha[edge];
            let distance = result[edge];
            writeln!(
                output,
                "{edge}\t{}\t{}\t{}\t{}\t{}",
                u8::from(origin_state.at(edge).is_binned),
                graph.edge_length(edge),
                format_number(initial, 6),
                format_number(distance, 6),
                format_number(initial * distance, 6),
            )?;
        }
        output.flush()?;
        Ok(result)
    }

    fn construct_binning_mask(&self, origin_state: &SoftBinsAssignment) -> SoftBinsAssignment {
        let graph = self.graph;
        let mut binned_edges = HashSet::new();
        let mut binned_length = 0;
        for (_, labels) in origin_state.iter() {
            if labels.is_binned && !labels.is_repetitive {
                binned_edges.insert(labels.e);
                binned_length += graph.edge_length(labels.e);
            }
        }
        eprintln!(
            "{} initially binned edges, total length {binned_length}",
            binned_edges.len()
        );

        let mut binned_after_dilation: HashSet<_> = binned_edges
            .iter()
            .flat_map(|&edge| [edge, graph.conjugate_edge(edge)])
            .collect();
        if let Some(&seed) = binned_edges.iter().next() {
            let mut dijkstra = create_dilation_dijkstra(
                graph.view().core(),
                &binned_edges,
                self.length_threshold,
                self.distance_bound,
                usize::MAX,
            );
            let vertices: HashSet<_> = binned_edges
                .iter()
                .map(|&edge| graph.edge_end(edge))
                .collect();
            dijkstra.run_from_vertices(graph.edge_end(seed), vertices);
            for (vertex, _) in dijkstra.reached() {
                for edge in graph.outgoing_edges(vertex) {
                    if graph.edge_length(edge) <= self.length_threshold {
                        binned_after_dilation.insert(edge);
                        binned_after_dilation.insert(graph.conjugate_edge(edge));
                    }
                }
            }
        }

        let length: usize = binned_after_dilation
            .iter()
            .map(|&edge| graph.edge_length(edge))
            .sum();
        eprintln!(
            "{} binned edges after dilation, total length {length}",
            binned_after_dilation.len()
        );
        let mut state = SoftBinsAssignment::new(graph.max_eid() as usize);
        for edge in graph.canonical_edges() {
            let mut labels = EdgeLabels {
                e: edge,
                is_binned: true,
                is_repetitive: false,
                labels_probabilities: LabelProbabilities::new(2),
            };
            labels
                .labels_probabilities
                .set(usize::from(binned_after_dilation.contains(&edge)), 1.0);
            state.emplace(edge, labels.clone());
            state.emplace(graph.conjugate_edge(edge), labels);
        }
        eprintln!("Constructed mask state");
        state
    }
}
