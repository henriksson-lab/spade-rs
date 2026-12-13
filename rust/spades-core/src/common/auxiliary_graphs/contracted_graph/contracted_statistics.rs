// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::{assembly_graph::core::graph::Graph, io::format_general_float};

use super::{
    contracted_graph::ContractedGraph, contracted_graph_builder::DbgContractedGraphFactory,
};

pub struct ContractedStatisticsExtractor<'g> {
    assembly_graph: &'g Graph,
}

impl<'g> ContractedStatisticsExtractor<'g> {
    pub fn new(assembly_graph: &'g Graph) -> Self {
        Self { assembly_graph }
    }

    pub fn count_loops(&self, graph: &ContractedGraph<'_>) -> usize {
        graph
            .vertices()
            .filter(|&vertex| {
                graph
                    .outgoing_entries(vertex)
                    .any(|(next, _)| next == vertex)
            })
            .count()
    }

    pub fn count_non_isolated(&self, graph: &ContractedGraph<'_>) -> usize {
        graph
            .vertices()
            .filter(|&vertex| graph.get_in_degree(vertex) > 0 || graph.get_out_degree(vertex) > 0)
            .count()
    }

    pub fn get_mean_weight(&self, graph: &ContractedGraph<'_>) -> f64 {
        let mut total_capacity = 0;
        let mut non_isolated = 0;
        for vertex in graph.vertices() {
            if graph.get_out_degree(vertex) > 0 || graph.get_in_degree(vertex) > 0 {
                total_capacity += graph.get_capacity(vertex);
                non_isolated += 1;
            }
        }
        eprintln!("Total capacity: {total_capacity}, Non isolated: {non_isolated}");
        total_capacity as f64 / non_isolated as f64
    }

    pub fn get_mean_weights(
        &self,
        thresholds: impl IntoIterator<Item = usize>,
        output_path: &Path,
    ) -> io::Result<()> {
        let mut threshold_to_mean_weight = BTreeMap::new();
        for threshold in thresholds {
            eprintln!("Constructing graph for {threshold}");
            let factory = DbgContractedGraphFactory::new(self.assembly_graph, |edge| {
                self.assembly_graph.edge_length(edge) >= threshold
            });
            let graph = factory.construct();
            eprintln!("Constructed graph");
            let mean_weight = self.get_mean_weight(&graph);
            eprintln!("Mean weight {}", format_general_float(mean_weight));
            threshold_to_mean_weight
                .entry(threshold)
                .or_insert(mean_weight);
        }
        let mut output = BufWriter::new(File::create(output_path)?);
        for (threshold, weight) in threshold_to_mean_weight {
            writeln!(output, "{threshold} {}", format_general_float(weight))?;
        }
        output.flush()
    }
}
