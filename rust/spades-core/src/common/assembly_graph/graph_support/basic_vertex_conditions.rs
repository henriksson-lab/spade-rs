// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::VertexId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;

pub trait VertexCondition {
    fn check(&self, graph: &PositionGraph, vertex: VertexId) -> bool;
}

pub struct CompressCondition;

impl VertexCondition for CompressCondition {
    fn check(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph.can_compress_vertex(vertex)
    }
}

pub struct IsolatedVertexCondition;

impl VertexCondition for IsolatedVertexCondition {
    fn check(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph.is_dead_start(vertex) && graph.is_dead_end(vertex)
    }
}

pub struct TerminalVertexCondition;

impl VertexCondition for TerminalVertexCondition {
    fn check(&self, graph: &PositionGraph, vertex: VertexId) -> bool {
        graph.incoming_edge_count(vertex) + graph.outgoing_edge_count(vertex) == 1
    }
}
