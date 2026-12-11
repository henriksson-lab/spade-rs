// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::graph_support::detail_coverage::FlankingCoverage;

use super::io_base::{IoSingle, IoSingleCodec};
use super::{BinIStream, BinOStream};

pub trait RawCoverageIndex {
    fn raw(&self, graph: &Graph, edge: EdgeId) -> u32;
    fn set_raw(&self, graph: &mut Graph, edge: EdgeId, value: u32);
}

impl RawCoverageIndex for CoverageIndex {
    fn raw(&self, graph: &Graph, edge: EdgeId) -> u32 {
        self.raw_coverage(graph, edge)
    }

    fn set_raw(&self, graph: &mut Graph, edge: EdgeId, value: u32) {
        self.set_raw_coverage(graph.core_mut(), edge, value);
    }
}

impl RawCoverageIndex for FlankingCoverage {
    fn raw(&self, graph: &Graph, edge: EdgeId) -> u32 {
        self.raw_coverage(graph, edge)
    }

    fn set_raw(&self, graph: &mut Graph, edge: EdgeId, value: u32) {
        self.set_raw_coverage(graph.core_mut(), edge, value);
    }
}

pub struct BaseCoverageIo<I> {
    index: I,
}

impl<I> BaseCoverageIo<I> {
    pub fn from_index(index: I) -> Self {
        Self { index }
    }
}

impl<I: RawCoverageIndex> IoSingleCodec<Graph> for BaseCoverageIo<I> {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        graph: &Graph,
    ) -> io::Result<()> {
        for edge in graph.canonical_edges() {
            stream.write(&edge)?.write(&self.index.raw(graph, edge))?;
        }
        stream.write(&EdgeId::NONE)?;
        Ok(())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        graph: &mut Graph,
    ) -> io::Result<()> {
        let mut entries = Vec::new();
        loop {
            let edge = stream.read::<EdgeId>()?;
            if !edge.is_valid() {
                break;
            }
            let coverage = stream.read::<u32>()?;
            if !graph.contains_edge(edge) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "coverage names a missing graph edge",
                ));
            }
            entries.push((edge, coverage));
        }

        for (edge, coverage) in entries {
            let conjugate = graph.conjugate_edge(edge);
            self.index.set_raw(graph, edge, coverage);
            if edge != conjugate {
                self.index.set_raw(graph, conjugate, coverage);
            }
        }
        Ok(())
    }
}

pub type CoverageIo = IoSingle<BaseCoverageIo<CoverageIndex>>;
pub type FlankingCoverageIo = IoSingle<BaseCoverageIo<FlankingCoverage>>;

impl Default for CoverageIo {
    fn default() -> Self {
        Self::new(
            "coverage",
            ".cvr",
            BaseCoverageIo::from_index(CoverageIndex),
        )
    }
}

impl FlankingCoverageIo {
    pub fn from_flanking_index(index: FlankingCoverage) -> Self {
        Self::new(
            "flanking coverage",
            ".flcvr",
            BaseCoverageIo::from_index(index),
        )
    }
}
