// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, BufRead, Write};

use super::action_handlers::ActionHandler;
use super::debruijn_data::DeBruijnDataMaster;
use super::graph_core::{EdgeId, GraphCore};
use crate::common::math::xmath;

pub struct CoverageIndex;

type Graph = GraphCore<DeBruijnDataMaster>;

impl CoverageIndex {
    pub fn set_raw_coverage(&self, graph: &mut Graph, edge: EdgeId, coverage: u32) {
        graph.edge_data_mut(edge).set_raw_coverage(coverage);
    }

    pub fn inc_raw_coverage(&self, graph: &mut Graph, edge: EdgeId, count: u32) {
        graph.edge_data_mut(edge).inc_raw_coverage(count as i32);
    }

    pub fn set_avg_coverage(&self, graph: &mut Graph, edge: EdgeId, coverage: f64) {
        let raw = xmath::round(coverage * graph.edge_length(edge) as f64) as i32 as u32;
        self.set_raw_coverage(graph, edge, raw);
    }

    pub fn coverage(&self, graph: &Graph, edge: EdgeId) -> f64 {
        f64::from(self.raw_coverage(graph, edge)) / graph.edge_length(edge) as f64
    }

    pub fn raw_coverage(&self, graph: &Graph, edge: EdgeId) -> u32 {
        graph.edge_data(edge).raw_coverage()
    }

    pub fn save(&self, graph: &Graph, edge: EdgeId, output: &mut impl Write) -> io::Result<()> {
        write!(output, "{:.6}", self.coverage(graph, edge))
    }

    pub fn load(
        &self,
        graph: &mut Graph,
        edge: EdgeId,
        input: &mut impl BufRead,
    ) -> io::Result<()> {
        loop {
            let buf = input.fill_buf()?;
            if buf.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "missing coverage value",
                ));
            }
            let space = buf
                .iter()
                .take_while(|byte| byte.is_ascii_whitespace())
                .count();
            let len = buf.len();
            input.consume(space);
            if space < len {
                break;
            }
        }
        let mut token = Vec::new();
        loop {
            let buf = input.fill_buf()?;
            if buf.is_empty() {
                break;
            }
            let len = buf.len();
            let size = buf
                .iter()
                .take_while(|byte| !byte.is_ascii_whitespace())
                .count();
            token.extend_from_slice(&buf[..size]);
            input.consume(size);
            if size < len {
                break;
            }
        }
        let coverage = std::str::from_utf8(&token)
            .ok()
            .and_then(|token| token.parse::<f64>().ok())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid coverage value"))?;
        self.set_avg_coverage(graph, edge, coverage);
        Ok(())
    }
}

impl ActionHandler<DeBruijnDataMaster> for CoverageIndex {
    fn handle_delete_edge(&mut self, graph: &mut Graph, edge: EdgeId) {
        self.set_raw_coverage(graph, edge, 0);
    }

    fn handle_merge(&mut self, graph: &mut Graph, old: &[EdgeId], new: EdgeId) {
        let coverage = old.iter().fold(0_u32, |sum, &edge| {
            sum.wrapping_add(self.raw_coverage(graph, edge))
        });
        self.set_raw_coverage(graph, new, coverage);
    }

    fn handle_glue(&mut self, graph: &mut Graph, new: EdgeId, first: EdgeId, second: EdgeId) {
        let coverage = self
            .raw_coverage(graph, first)
            .wrapping_add(self.raw_coverage(graph, second));
        self.set_raw_coverage(graph, new, coverage);
    }

    fn handle_split(&mut self, graph: &mut Graph, old: EdgeId, first: EdgeId, second: EdgeId) {
        let avg = self.coverage(graph, old);
        let raw1 = (xmath::round(avg * graph.edge_length(first) as f64) as i32).max(1) as u32;
        self.set_raw_coverage(graph, first, raw1);
        if old == graph.conjugate_edge(old) {
            let rc = graph.conjugate_edge(first);
            self.set_raw_coverage(graph, rc, raw1);
        }
        let raw2 = (xmath::round(avg * graph.edge_length(second) as f64) as i32).max(1) as u32;
        self.set_raw_coverage(graph, second, raw2);
    }

    fn is_thread_safe(&self) -> bool {
        true
    }
}
