// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::{
    components::{graph_component::GraphComponent, splitters::long_edges_exclusive_splitter},
    core::graph::{EdgeId, VertexId},
    dijkstra::dijkstra_helper::create_bounded_dijkstra_with_traceback,
    paths::bidirectional_path::{BidirectionalPath, Gap, PathGraph, SimpleBidirectionalPath},
};

use super::pe_utils::GraphCoverageMap;

pub struct LoopTraverser<'a> {
    graph: &'a PathGraph,
    coverage: &'a GraphCoverageMap,
    long_edge_limit: usize,
    component_size_limit: usize,
    shortest_path_limit: usize,
}

impl<'a> LoopTraverser<'a> {
    const DIJKSTRA_LIMIT: usize = 3000;
    const BASIC_N_CNT: usize = 100;

    pub fn new(
        graph: &'a PathGraph,
        coverage: &'a GraphCoverageMap,
        long_edge_limit: usize,
        component_size_limit: usize,
        shortest_path_limit: usize,
    ) -> Self {
        Self {
            graph,
            coverage,
            long_edge_limit,
            component_size_limit,
            shortest_path_limit,
        }
    }

    fn any_tips_in_component(&self, component: &GraphComponent<'_, PathGraph>) -> bool {
        component.edge_iter().any(|edge| {
            self.graph.is_dead_start(self.graph.edge_start(edge))
                || self.graph.is_dead_end(self.graph.edge_end(edge))
        })
    }

    fn find_start(&self, component: &BTreeSet<VertexId>) -> Option<EdgeId> {
        let mut result = None;
        for &vertex in component {
            for edge in self.graph.incoming_edges(vertex) {
                if !component.contains(&self.graph.edge_start(edge))
                    && result.replace(edge).is_some()
                {
                    return None;
                }
            }
        }
        result
    }

    fn find_finish(&self, component: &BTreeSet<VertexId>) -> Option<EdgeId> {
        let mut result = None;
        for &vertex in component {
            for edge in self.graph.outgoing_edges(vertex) {
                if !component.contains(&self.graph.edge_end(edge)) && result.replace(edge).is_some()
                {
                    return None;
                }
            }
        }
        result
    }

    fn is_end_inside_component(
        &self,
        path: impl IntoIterator<Item = EdgeId>,
        component: &BTreeSet<VertexId>,
    ) -> bool {
        let mut path = path.into_iter().peekable();
        let Some(&first) = path.peek() else {
            return false;
        };
        component.contains(&self.graph.edge_start(first))
            && path.all(|edge| component.contains(&self.graph.edge_end(edge)))
    }

    fn is_entrance_end_inside_component(
        &self,
        path: &BidirectionalPath,
        entrance: EdgeId,
        component: &BTreeSet<VertexId>,
        conjugate: bool,
    ) -> bool {
        let position = path.find_last(entrance);
        assert_ne!(position, -1, "component edge is absent from path");
        let position = position as usize;
        if position == path.size() - 1 {
            let end = self.graph.edge_end(path.back());
            return component.contains(&if conjugate {
                self.graph.conjugate_vertex(end)
            } else {
                end
            });
        }
        let suffix = path.sub_path_from(self.graph, position + 1);
        if conjugate {
            return self.is_end_inside_component(suffix.conjugate(self.graph).iter(), component);
        }
        self.is_end_inside_component(suffix.iter(), component)
    }

    fn traverse_loop(&self, start: EdgeId, end: EdgeId, component: &BTreeSet<VertexId>) -> bool {
        let start_cover: Vec<_> = self
            .coverage
            .get_covering_paths(start)
            .iter()
            .filter_map(|path| path.upgrade())
            .collect();
        let end_cover: Vec<_> = self
            .coverage
            .get_covering_paths(end)
            .iter()
            .filter_map(|path| path.upgrade())
            .collect();
        if start_cover.iter().any(|path| path.contains(end)) {
            return false;
        }
        let ([start_path], [end_path]) = (start_cover.as_slice(), end_cover.as_slice()) else {
            return false;
        };
        let end_conjugate = end_path
            .get_conj_path()
            .expect("container owns conjugate path");
        if start_path.get_id() == end_conjugate.get_id() {
            return false;
        }
        if !self.is_entrance_end_inside_component(start_path, start, component, false)
            || !self.is_entrance_end_inside_component(
                &end_conjugate,
                self.graph.conjugate_edge(end),
                component,
                true,
            )
        {
            return false;
        }
        let common = Self::common_end_size(&start_path.simple_path(), &end_path.simple_path());
        if common == 0 && !start_path.is_empty() && !end_path.is_empty() {
            let last = self.graph.edge_end(start_path.back());
            let first = self.graph.edge_start(end_path.front());
            if first != last {
                let mut dijkstra = create_bounded_dijkstra_with_traceback(
                    self.graph,
                    self.shortest_path_limit,
                    Self::DIJKSTRA_LIMIT,
                );
                dijkstra.run(last);
                let shortest_path = dijkstra.get_shortest_path_to(first);
                if shortest_path.is_empty()
                    || !self.is_end_inside_component(shortest_path, component)
                {
                    return false;
                }
            }
        }
        let gap = Gap::new((self.graph.master().k() as usize + Self::BASIC_N_CNT) as i32);
        start_path.push_back_path(self.graph, &end_path.sub_path_from(self.graph, common), gap);
        end_path.clear(self.graph);
        true
    }

    fn contains_long_edges(&self, component: &GraphComponent<'_, PathGraph>) -> bool {
        component
            .edge_iter()
            .any(|edge| self.graph.edge_length(edge) > self.long_edge_limit)
    }

    fn common_end_size(start: &SimpleBidirectionalPath, end: &SimpleBidirectionalPath) -> usize {
        if end.is_empty() {
            return 0;
        }
        for begin in start.find_all(end.front(), 0) {
            let length = start.size() - begin;
            if length <= end.size() && start.iter().skip(begin).eq(end.iter().take(length)) {
                return length;
            }
        }
        0
    }

    pub fn traverse_all_loops(&self) -> usize {
        let mut traversed = 0;
        let mut splitter = long_edges_exclusive_splitter(self.long_edge_limit);
        while let Some(component) = splitter.next(self.graph) {
            if component.v_size() > self.component_size_limit
                || self.contains_long_edges(&component)
                || self.any_tips_in_component(&component)
            {
                continue;
            }
            let vertices = component.vertices();
            if let (Some(start), Some(finish)) =
                (self.find_start(vertices), self.find_finish(vertices))
            {
                traversed += usize::from(self.traverse_loop(start, finish, vertices));
            }
        }
        traversed
    }
}
