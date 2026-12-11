// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, BufRead, Write};

use crate::common::math::xmath;

use super::super::core::action_handlers::{ActionHandler, GraphActionHandler};
use super::super::core::coverage::CoverageIndex;
use super::super::core::debruijn_data::DeBruijnDataMaster;
use super::super::core::graph_core::{EdgeId, GraphCore, VertexId};
use super::super::core::observable_graph::{HandlerId, ObservableGraph};

type Graph = GraphCore<DeBruijnDataMaster>;

/// Coverage over the first `averaging_range` positions of each oriented edge.
#[derive(Clone, Copy)]
pub struct FlankingCoverage {
    averaging_range: usize,
}

impl FlankingCoverage {
    pub const fn new(averaging_range: usize) -> Self {
        Self { averaging_range }
    }

    pub fn attach(&self, graph: &mut ObservableGraph<DeBruijnDataMaster>) -> HandlerId {
        graph.add_action_handler(GraphActionHandler::new("FlankingCoverage", *self))
    }

    pub fn set_raw_coverage(&self, graph: &mut Graph, edge: EdgeId, coverage: u32) {
        graph.edge_data_mut(edge).set_flanking_coverage(coverage);
    }

    pub fn raw_coverage(&self, graph: &Graph, edge: EdgeId) -> u32 {
        graph.edge_data(edge).flanking_coverage()
    }

    fn edge_averaging_range(&self, graph: &Graph, edge: EdgeId) -> usize {
        graph.edge_length(edge).min(self.averaging_range)
    }

    fn average_flanking_coverage(&self, graph: &Graph, edge: EdgeId) -> f64 {
        f64::from(self.raw_coverage(graph, edge)) / self.edge_averaging_range(graph, edge) as f64
    }

    fn interpolate_coverage(&self, graph: &Graph, edge: EdgeId, length: usize) -> u32 {
        debug_assert!(length <= self.averaging_range && length < graph.edge_length(edge));
        xmath::round(self.average_flanking_coverage(graph, edge) * length as f64) as u32
    }

    fn set_coverage_similar_to_average_flanking(
        &self,
        graph: &mut Graph,
        target: EdgeId,
        source: EdgeId,
    ) {
        let value = self.average_flanking_coverage(graph, source)
            * self.edge_averaging_range(graph, target) as f64;
        self.set_raw_coverage(graph, target, xmath::round(value) as u32);
    }

    fn set_coverage_similar_to_average_global(
        &self,
        graph: &mut Graph,
        target: EdgeId,
        source: EdgeId,
    ) {
        let value =
            CoverageIndex.coverage(graph, source) * self.edge_averaging_range(graph, target) as f64;
        self.set_raw_coverage(graph, target, xmath::round(value) as u32);
    }

    pub fn averaging_range(&self) -> usize {
        self.averaging_range
    }

    pub fn inc_raw_coverage(&self, graph: &mut Graph, edge: EdgeId, count: u32) {
        graph
            .edge_data_mut(edge)
            .inc_flanking_coverage(count as i32);
    }

    pub fn coverage_of_start(&self, graph: &Graph, edge: EdgeId) -> f64 {
        self.average_flanking_coverage(graph, edge)
    }

    pub fn coverage_of_end(&self, graph: &Graph, edge: EdgeId) -> f64 {
        self.coverage_of_start(graph, graph.conjugate_edge(edge))
    }

    pub fn local_coverage(&self, graph: &Graph, edge: EdgeId, vertex: VertexId) -> f64 {
        if graph.edge_start(edge) == vertex {
            self.get_in_cov(graph, edge)
        } else if graph.edge_end(edge) == vertex {
            self.get_out_cov(graph, edge)
        } else {
            debug_assert!(false, "vertex is not incident to the edge");
            0.0
        }
    }

    pub fn get_in_cov(&self, graph: &Graph, edge: EdgeId) -> f64 {
        self.coverage_of_start(graph, edge)
    }

    pub fn get_out_cov(&self, graph: &Graph, edge: EdgeId) -> f64 {
        self.coverage_of_end(graph, edge)
    }

    pub fn save(&self, graph: &Graph, edge: EdgeId, output: &mut impl Write) -> io::Result<()> {
        write!(output, "{}", self.raw_coverage(graph, edge))
    }

    pub fn load(
        &self,
        graph: &mut Graph,
        edge: EdgeId,
        input: &mut impl BufRead,
    ) -> io::Result<()> {
        loop {
            let buffer = input.fill_buf()?;
            if buffer.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "missing flanking coverage value",
                ));
            }
            let whitespace = buffer
                .iter()
                .take_while(|byte| byte.is_ascii_whitespace())
                .count();
            let exhausted = whitespace == buffer.len();
            input.consume(whitespace);
            if !exhausted {
                break;
            }
        }

        let mut token = Vec::new();
        loop {
            let buffer = input.fill_buf()?;
            if buffer.is_empty() {
                break;
            }
            let size = buffer
                .iter()
                .take_while(|byte| !byte.is_ascii_whitespace())
                .count();
            let exhausted = size == buffer.len();
            token.extend_from_slice(&buffer[..size]);
            input.consume(size);
            if !exhausted {
                break;
            }
        }
        let coverage = std::str::from_utf8(&token)
            .ok()
            .and_then(|token| {
                if let Some(magnitude) = token.strip_prefix('-') {
                    magnitude.parse::<u32>().ok().map(u32::wrapping_neg)
                } else {
                    token.parse::<u32>().ok()
                }
            })
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid flanking coverage value",
                )
            })?;
        self.set_raw_coverage(graph, edge, coverage);
        Ok(())
    }
}

impl ActionHandler<DeBruijnDataMaster> for FlankingCoverage {
    fn handle_merge(&mut self, graph: &mut Graph, old: &[EdgeId], new: EdgeId) {
        let mut remaining = self.averaging_range;
        let mut coverage = 0_u32;
        for &edge in old {
            let length = graph.edge_length(edge);
            if remaining >= length {
                coverage = coverage.wrapping_add(self.raw_coverage(graph, edge));
                remaining -= length;
            } else {
                if remaining != 0 {
                    coverage =
                        coverage.wrapping_add(self.interpolate_coverage(graph, edge, remaining));
                }
                break;
            }
        }
        self.set_raw_coverage(graph, new, coverage);
    }

    fn handle_glue(&mut self, graph: &mut Graph, new: EdgeId, first: EdgeId, second: EdgeId) {
        let coverage = self
            .raw_coverage(graph, first)
            .wrapping_add(self.raw_coverage(graph, second));
        self.set_raw_coverage(graph, new, coverage);
    }

    fn handle_split(&mut self, graph: &mut Graph, old: EdgeId, first: EdgeId, second: EdgeId) {
        self.set_coverage_similar_to_average_flanking(graph, first, old);
        self.set_coverage_similar_to_average_global(graph, second, old);
        if old == graph.conjugate_edge(old) {
            let conjugate = graph.conjugate_edge(first);
            self.set_coverage_similar_to_average_global(graph, conjugate, old);
        }
    }

    fn handle_delete_edge(&mut self, graph: &mut Graph, edge: EdgeId) {
        self.set_raw_coverage(graph, edge, 0);
    }

    fn is_thread_safe(&self) -> bool {
        true
    }
}
