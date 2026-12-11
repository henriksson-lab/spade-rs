// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::{
    assembly_graph::{
        core::{graph::Graph, graph_core::EdgeId},
        graph_support::{
            basic_edge_conditions::{EdgeCondition, LengthUpperBound},
            edge_removal::EdgeRemovalHandler,
            parallel_processing::ParallelEdgeRemovingAlgorithm,
        },
        index::edge_position_index::PositionGraph,
    },
    modules::simplification::tip_clipper::AtCondition,
};

pub fn low_complexity_tip_clipper_instance<'a>(
    graph: &mut Graph,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    chunk_cnt: usize,
) -> ParallelEdgeRemovingAlgorithm<'a, impl EdgeCondition + Sync + use<>> {
    let length = LengthUpperBound::new(200);
    let condition = AtCondition::new(0.8, true);
    ParallelEdgeRemovingAlgorithm::new(
        graph,
        move |graph: &PositionGraph, edge: EdgeId| {
            length.check(graph, edge) && condition.check(graph, edge)
        },
        chunk_cnt,
        removal_handler,
        true,
        |_, _| (),
        true,
        None,
    )
}

pub fn low_complexity_short_edge_remover_instance<'a>(
    graph: &mut Graph,
    removal_handler: Option<Box<EdgeRemovalHandler<'a>>>,
    chunk_cnt: usize,
) -> ParallelEdgeRemovingAlgorithm<'a, impl EdgeCondition + Sync + use<>> {
    let length = LengthUpperBound::new(1);
    let condition = AtCondition::new(0.8, false);
    ParallelEdgeRemovingAlgorithm::new(
        graph,
        move |graph: &PositionGraph, edge: EdgeId| {
            length.check(graph, edge) && condition.check(graph, edge)
        },
        chunk_cnt,
        removal_handler,
        true,
        |_, _| (),
        true,
        None,
    )
}
