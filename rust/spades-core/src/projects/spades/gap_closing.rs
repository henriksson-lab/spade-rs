// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

pub use crate::common::alignment::gap_info::GapDescription;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    TerminalVertexCondition, VertexCondition,
};
use crate::common::assembly_graph::graph_support::edge_removal::EdgeRemover;
use crate::common::modules::simplification::compressor::Compressor;
use crate::common::sequence::sequence::Sequence;

pub struct GapJoiner<'a> {
    graph: &'a mut Graph,
}

impl<'a> GapJoiner<'a> {
    pub fn new(graph: &'a mut Graph) -> Self {
        Self { graph }
    }

    fn clip_end(&mut self, edge: EdgeId, to_trim: usize) -> EdgeId {
        let length = self.graph.edge_length(edge);
        assert!(to_trim < length);
        assert!(TerminalVertexCondition.check(self.graph, self.graph.edge_end(edge)));
        assert_ne!(edge, self.graph.conjugate_edge(edge));
        if to_trim == 0 {
            return edge;
        }
        let (first, second) = self.graph.split_edge(edge, length - to_trim);
        EdgeRemover::new(self.graph, None).delete_edge(second);
        first
    }

    fn clip_start(&mut self, edge: EdgeId, to_trim: usize) -> EdgeId {
        let reverse = self.clip_end(self.graph.conjugate_edge(edge), to_trim);
        self.graph.conjugate_edge(reverse)
    }

    fn add_edge(&mut self, start: VertexId, end: VertexId, gap: &Sequence) -> EdgeId {
        let head = &self.graph.vertex_nucls(start) + gap;
        let sequence = &head + &self.graph.vertex_nucls(end);
        self.graph.add_sequence_edge(start, end, &sequence)
    }

    pub fn join(&mut self, gap: &GapDescription, compress: bool) -> EdgeId {
        assert_ne!(gap.left(), gap.right());
        assert_ne!(gap.left(), self.graph.conjugate_edge(gap.right()));
        let start = self.clip_end(gap.left(), gap.left_trim());
        let end = self.clip_start(gap.right(), gap.right_trim());
        let edge = self.add_edge(
            self.graph.edge_end(start),
            self.graph.edge_start(end),
            gap.filling_seq(),
        );
        if compress {
            let start = self.graph.edge_start(edge);
            Compressor::new(true).compress_vertex_edge_id(self.graph, start)
        } else {
            edge
        }
    }
}
