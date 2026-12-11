// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io;
use std::iter::Peekable;

use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::core::graph_core::GraphCore;

use super::read_stream::ReadStreamSource;
use super::single_read::SingleReadSeq;

type CanonicalEdges<'a> = Peekable<Box<dyn Iterator<Item = EdgeId> + Send + 'a>>;

pub struct EdgeSequencesStream<'a> {
    graph: &'a GraphCore<DeBruijnDataMaster>,
    edge_iterator: CanonicalEdges<'a>,
}

impl<'a> EdgeSequencesStream<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self {
            graph,
            edge_iterator: Self::canonical_edges(graph),
        }
    }

    fn canonical_edges(graph: &'a GraphCore<DeBruijnDataMaster>) -> CanonicalEdges<'a> {
        let edges: Box<dyn Iterator<Item = EdgeId> + Send + 'a> = Box::new(graph.canonical_edges());
        edges.peekable()
    }
}

impl ReadStreamSource<SingleReadSeq> for EdgeSequencesStream<'_> {
    fn is_open(&self) -> bool {
        true
    }

    fn eof(&mut self) -> bool {
        self.edge_iterator.peek().is_none()
    }

    fn read(&mut self, value: &mut SingleReadSeq) -> io::Result<()> {
        let edge = self.edge_iterator.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "edge sequence stream exhausted",
            )
        })?;
        *value = SingleReadSeq::new(self.graph.edge_data(edge).nucls().clone(), (0, 0), u64::MAX);
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        self.edge_iterator = Self::canonical_edges(self.graph);
        Ok(())
    }
}
