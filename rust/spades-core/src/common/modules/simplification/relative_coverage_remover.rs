// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::components::splitters::HighCoverageComponentFinder;
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::assembly_graph::graph_support::basic_edge_conditions::EdgeCondition;
use crate::common::assembly_graph::graph_support::comparators::CoverageComparator;
use crate::common::assembly_graph::graph_support::detail_coverage::FlankingCoverage;
use crate::common::assembly_graph::graph_support::edge_removal::{
    ComponentRemovalHandler, ComponentRemover,
};
use crate::common::assembly_graph::graph_support::parallel_processing::{
    ParallelChunks, ParallelInterestingElementFinder, PersistentAlgorithmBase,
    PersistentProcessingAlgorithm,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::math::xmath;

pub struct Component<'a> {
    graph: &'a PositionGraph,
    edges: BTreeSet<EdgeId>,
    inner_vertices: BTreeSet<VertexId>,
    border: BTreeSet<VertexId>,
    terminating_vertices: BTreeSet<VertexId>,
    cumulative_length: usize,
    contains_deadends: bool,
}

impl<'a> Component<'a> {
    pub fn new(graph: &'a PositionGraph, edge: EdgeId) -> Self {
        Self {
            graph,
            edges: BTreeSet::from([edge]),
            inner_vertices: BTreeSet::new(),
            border: BTreeSet::from([graph.edge_start(edge), graph.edge_end(edge)]),
            terminating_vertices: BTreeSet::new(),
            cumulative_length: graph.edge_length(edge),
            contains_deadends: false,
        }
    }

    fn opposite_end(&self, edge: EdgeId, vertex: VertexId) -> VertexId {
        let start = self.graph.edge_start(edge);
        let end = self.graph.edge_end(edge);
        assert!(start == vertex || end == vertex);
        if start == vertex { end } else { start }
    }

    fn remove_from_border(&mut self, vertex: VertexId) {
        assert!(self.border.remove(&vertex));
    }

    pub fn make_inner(&mut self, vertex: VertexId) {
        assert!(self.border.contains(&vertex));
        if self.graph.is_dead_end(vertex) || self.graph.is_dead_start(vertex) {
            self.contains_deadends = true;
        }

        self.inner_vertices.insert(vertex);
        for edge in self.graph.incident_edges(vertex) {
            if self.edges.insert(edge) {
                self.cumulative_length = self
                    .cumulative_length
                    .wrapping_add(self.graph.edge_length(edge));
                let other_end = self.opposite_end(edge, vertex);
                if !self.inner_vertices.contains(&other_end) {
                    self.border.insert(other_end);
                }
            }
        }
        self.remove_from_border(vertex);
    }

    pub fn terminate_on_vertex(&mut self, vertex: VertexId) {
        self.terminating_vertices.insert(vertex);
        self.remove_from_border(vertex);
    }

    pub fn next_border_vertex(&self) -> VertexId {
        *self.border.first().expect("nonempty component border")
    }

    pub fn is_border_empty(&self) -> bool {
        self.border.is_empty()
    }

    pub fn edges(&self) -> &BTreeSet<EdgeId> {
        &self.edges
    }

    pub fn contains(&self, edge: EdgeId) -> bool {
        self.edges.contains(&edge)
    }

    pub fn terminating_vertices(&self) -> &BTreeSet<VertexId> {
        &self.terminating_vertices
    }

    pub fn terminating_edges(&self) -> BTreeSet<EdgeId> {
        self.terminating_vertices
            .iter()
            .flat_map(|&vertex| self.graph.incident_edges(vertex))
            .filter(|&edge| self.contains(edge))
            .collect()
    }

    pub fn terminating_in_edges(&self) -> BTreeSet<EdgeId> {
        self.terminating_vertices
            .iter()
            .flat_map(|&vertex| self.graph.outgoing_edges(vertex))
            .filter(|&edge| self.contains(edge))
            .collect()
    }

    pub fn terminating_out_edges(&self) -> BTreeSet<EdgeId> {
        self.terminating_vertices
            .iter()
            .flat_map(|&vertex| self.graph.incoming_edges(vertex))
            .filter(|&edge| self.contains(edge))
            .collect()
    }

    pub fn g(&self) -> &'a PositionGraph {
        self.graph
    }

    pub fn inner_vertex_count(&self) -> usize {
        self.inner_vertices.len()
    }

    pub fn length(&self) -> usize {
        self.cumulative_length
    }

    pub fn contains_deadends(&self) -> bool {
        self.contains_deadends
    }
}

pub struct RelativeAvgCovHelper {
    min_coverage_gap: f64,
}

impl RelativeAvgCovHelper {
    pub fn new(min_coverage_gap: f64) -> Self {
        assert!(xmath::gr(min_coverage_gap, 1.0));
        Self { min_coverage_gap }
    }

    pub fn max_coverage(
        &self,
        graph: &PositionGraph,
        edges: impl IntoIterator<Item = EdgeId>,
    ) -> f64 {
        edges
            .into_iter()
            .map(|edge| CoverageIndex.coverage(graph, edge))
            .fold(0.0, f64::max)
    }

    pub fn check_any_highly_covered(
        &self,
        graph: &PositionGraph,
        edges: impl IntoIterator<Item = EdgeId>,
        base_coverage: f64,
    ) -> bool {
        xmath::gr(
            self.max_coverage(graph, edges),
            base_coverage * self.min_coverage_gap,
        )
    }

    pub fn any_highly_covered_on_both_sides(
        &self,
        graph: &PositionGraph,
        vertex: VertexId,
        base_coverage: f64,
    ) -> bool {
        self.check_any_highly_covered(graph, graph.incoming_edges(vertex), base_coverage)
            && self.check_any_highly_covered(graph, graph.outgoing_edges(vertex), base_coverage)
    }

    pub fn any_highly_covered_on_four_sides(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let coverage = CoverageIndex.coverage(graph, edge);
        self.any_highly_covered_on_both_sides(graph, graph.edge_start(edge), coverage)
            && self.any_highly_covered_on_both_sides(graph, graph.edge_end(edge), coverage)
    }

    pub fn relative_coverage_to_report(
        &self,
        graph: &PositionGraph,
        vertex: VertexId,
        base_coverage: f64,
    ) -> f64 {
        self.max_coverage(graph, graph.outgoing_edges(vertex))
            .min(self.max_coverage(graph, graph.incoming_edges(vertex)))
            / base_coverage
    }
}

pub struct RelativeCoverageHelper {
    flanking_cov: FlankingCoverage,
    min_coverage_gap: f64,
}

impl RelativeCoverageHelper {
    pub fn new(flanking_cov: FlankingCoverage, min_coverage_gap: f64) -> Self {
        assert!(xmath::gr(min_coverage_gap, 1.0));
        Self {
            flanking_cov,
            min_coverage_gap,
        }
    }

    pub fn local_coverage(&self, graph: &PositionGraph, edge: EdgeId, vertex: VertexId) -> f64 {
        self.flanking_cov.local_coverage(graph, edge, vertex)
    }

    pub fn max_local_coverage(
        &self,
        graph: &PositionGraph,
        edges: impl IntoIterator<Item = EdgeId>,
        vertex: VertexId,
    ) -> f64 {
        edges
            .into_iter()
            .map(|edge| self.local_coverage(graph, edge, vertex))
            .fold(0.0, f64::max)
    }

    pub fn check_any_highly_covered(
        &self,
        graph: &PositionGraph,
        edges: impl IntoIterator<Item = EdgeId>,
        vertex: VertexId,
        base_coverage: f64,
    ) -> bool {
        xmath::gr(
            self.max_local_coverage(graph, edges, vertex),
            base_coverage * self.min_coverage_gap,
        )
    }

    pub fn any_highly_covered_on_both_sides(
        &self,
        graph: &PositionGraph,
        vertex: VertexId,
        base_coverage: f64,
    ) -> bool {
        self.check_any_highly_covered(graph, graph.incoming_edges(vertex), vertex, base_coverage)
            && self.check_any_highly_covered(
                graph,
                graph.outgoing_edges(vertex),
                vertex,
                base_coverage,
            )
    }

    pub fn any_highly_covered_on_four_sides(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let start = graph.edge_start(edge);
        let end = graph.edge_end(edge);
        self.any_highly_covered_on_both_sides(graph, start, self.local_coverage(graph, edge, start))
            && self.any_highly_covered_on_both_sides(
                graph,
                end,
                self.local_coverage(graph, edge, end),
            )
    }

    pub fn relative_coverage_to_report(
        &self,
        graph: &PositionGraph,
        vertex: VertexId,
        base_coverage: f64,
    ) -> f64 {
        self.max_local_coverage(graph, graph.outgoing_edges(vertex), vertex)
            .min(self.max_local_coverage(graph, graph.incoming_edges(vertex), vertex))
            / base_coverage
    }
}

pub struct RelativeCovDisconnectionCondition {
    rel_helper: RelativeAvgCovHelper,
    diff_mult: f64,
    min_neighborhood_size: usize,
}

impl RelativeCovDisconnectionCondition {
    pub fn new(diff_mult: f64, min_neighborhood_size: usize) -> Self {
        Self {
            rel_helper: RelativeAvgCovHelper::new(diff_mult),
            diff_mult,
            min_neighborhood_size,
        }
    }
}

impl EdgeCondition for RelativeCovDisconnectionCondition {
    fn check(&self, graph: &PositionGraph, edge: EdgeId) -> bool {
        let vertex = graph.edge_start(edge);
        let coverage = CoverageIndex.coverage(graph, edge);
        self.rel_helper
            .any_highly_covered_on_both_sides(graph, vertex, coverage)
            && HighCoverageComponentFinder::new(
                graph,
                coverage * self.diff_mult,
                self.min_neighborhood_size,
            )
            .cumulative_edge_length(vertex)
                >= self.min_neighborhood_size
    }
}

pub mod component_remover {
    use std::collections::{BTreeMap, BTreeSet};
    use std::fs;
    use std::io;
    use std::path::{Path, PathBuf};
    use std::sync::atomic::{AtomicU32, Ordering};

    use super::{Component, RelativeCoverageHelper};
    use crate::common::assembly_graph::components::graph_component::GraphComponent;
    use crate::common::assembly_graph::components::splitters::ComponentCloser;
    use crate::common::assembly_graph::core::coverage::CoverageIndex;
    use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
    use crate::common::assembly_graph::graph_support::detail_coverage::FlankingCoverage;
    use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
    use crate::common::math::xmath;

    pub struct LongestPathFinder<'a, 'graph> {
        component: &'a Component<'graph>,
        max_distance: BTreeMap<VertexId, i32>,
        vertex_stack: Vec<VertexId>,
        cycle_detected: bool,
    }

    impl<'a, 'graph> LongestPathFinder<'a, 'graph> {
        pub const NOT_FOUND: usize = usize::MAX;

        pub fn new(component: &'a Component<'graph>) -> Self {
            Self {
                component,
                max_distance: BTreeMap::new(),
                vertex_stack: Vec::new(),
                cycle_detected: false,
            }
        }

        fn try_get_max_distance(&mut self, vertex: VertexId) -> Option<i32> {
            if let Some(&distance) = self.max_distance.get(&vertex) {
                return Some(distance);
            }
            let graph = self.component.g();
            let mut distance = i32::MIN;
            for edge in graph.incoming_edges(vertex) {
                if !self.component.contains(edge) {
                    continue;
                }
                let start = graph.edge_start(edge);
                if let Some(&prefix) = self.max_distance.get(&start) {
                    distance = distance.max(prefix.wrapping_add(graph.edge_length(edge) as i32));
                } else {
                    if self.vertex_stack.contains(&start) {
                        self.cycle_detected = true;
                    }
                    self.vertex_stack.push(start);
                    return None;
                }
            }

            if self.component.terminating_vertices().contains(&vertex) {
                distance = distance.max(0);
            }
            Some(distance)
        }

        fn process_vertex(&mut self, init_vertex: VertexId) {
            self.vertex_stack.push(init_vertex);
            while let Some(&vertex) = self.vertex_stack.last() {
                if self.cycle_detected {
                    return;
                }
                if let Some(distance) = self.try_get_max_distance(vertex) {
                    self.max_distance.insert(vertex, distance);
                    self.vertex_stack.pop();
                }
            }
        }

        pub fn find(&mut self) -> usize {
            let mut longest = 0;
            for &vertex in self.component.terminating_vertices() {
                self.process_vertex(vertex);
                if self.cycle_detected {
                    return Self::NOT_FOUND;
                }
                longest = longest.max(self.max_distance[&vertex]);
            }
            if longest == 0 {
                Self::NOT_FOUND
            } else {
                longest as usize
            }
        }
    }

    pub struct ComponentChecker {
        vertex_count_limit: usize,
        length_bound: usize,
        tip_allowing_length_bound: usize,
        longest_connecting_path_bound: usize,
        max_coverage: f64,
    }

    impl ComponentChecker {
        pub fn new(
            vertex_count_limit: usize,
            length_bound: usize,
            tip_allowing_length_bound: usize,
            longest_connecting_path_bound: usize,
            max_coverage: f64,
        ) -> Self {
            Self {
                vertex_count_limit,
                length_bound,
                tip_allowing_length_bound,
                longest_connecting_path_bound,
                max_coverage,
            }
        }

        fn coverage_check(&self, component: &Component<'_>) -> bool {
            component.edges().iter().all(|&edge| {
                !xmath::gr(
                    CoverageIndex.coverage(component.g(), edge),
                    self.max_coverage,
                )
            })
        }

        pub fn size_check(&self, component: &Component<'_>) -> bool {
            component.inner_vertex_count() <= self.vertex_count_limit
        }

        pub fn full_check(&self, component: &Component<'_>) -> bool {
            let longest = LongestPathFinder::new(component).find();
            if longest != LongestPathFinder::NOT_FOUND
                && longest >= self.longest_connecting_path_bound
            {
                return false;
            }
            if (!component.contains_deadends() && component.length() > self.length_bound)
                || component.length() > self.tip_allowing_length_bound
            {
                return false;
            }
            self.size_check(component) && self.coverage_check(component)
        }
    }

    pub struct InnerComponentSearcher<'a, 'graph> {
        rel_helper: &'a RelativeCoverageHelper,
        checker: &'a ComponentChecker,
        component: Component<'graph>,
    }

    impl<'a, 'graph> InnerComponentSearcher<'a, 'graph> {
        pub fn new(
            graph: &'graph PositionGraph,
            rel_helper: &'a RelativeCoverageHelper,
            checker: &'a ComponentChecker,
            first_edge: EdgeId,
        ) -> Self {
            Self {
                rel_helper,
                checker,
                component: Component::new(graph, first_edge),
            }
        }

        pub fn find_component(&mut self) -> bool {
            while !self.component.is_border_empty() {
                if !self.checker.size_check(&self.component) {
                    return false;
                }
                let vertex = self.component.next_border_vertex();
                if self.is_terminate_vertex(vertex) {
                    self.component.terminate_on_vertex(vertex);
                } else {
                    self.component.make_inner(vertex);
                    if self.component.terminating_vertices().contains(&vertex) {
                        return false;
                    }
                }
            }
            self.checker.full_check(&self.component)
        }

        pub fn component(&self) -> &Component<'graph> {
            &self.component
        }

        fn is_terminate_vertex(&self, vertex: VertexId) -> bool {
            let graph = self.component.g();
            let base_coverage = self.rel_helper.max_local_coverage(
                graph,
                self.retain_edges_from_component(graph.incident_edges(vertex)),
                vertex,
            );
            self.check_any_filtered_highly_covered(
                graph.outgoing_edges(vertex),
                vertex,
                base_coverage,
            ) && self.check_any_filtered_highly_covered(
                graph.incoming_edges(vertex),
                vertex,
                base_coverage,
            )
        }

        fn check_any_filtered_highly_covered(
            &self,
            edges: impl IntoIterator<Item = EdgeId>,
            vertex: VertexId,
            base_coverage: f64,
        ) -> bool {
            self.rel_helper.check_any_highly_covered(
                self.component.g(),
                self.filter_edges_from_component(edges),
                vertex,
                base_coverage,
            )
        }

        fn filter_edges_from_component<'b>(
            &'b self,
            edges: impl IntoIterator<Item = EdgeId> + 'b,
        ) -> impl Iterator<Item = EdgeId> + 'b {
            edges
                .into_iter()
                .filter(|&edge| !self.component.contains(edge))
        }

        fn retain_edges_from_component<'b>(
            &'b self,
            edges: impl IntoIterator<Item = EdgeId> + 'b,
        ) -> impl Iterator<Item = EdgeId> + 'b {
            edges
                .into_iter()
                .filter(|&edge| self.component.contains(edge))
        }
    }

    pub type RelativeComponentPictureWriter<'a> =
        dyn Fn(&GraphComponent<'_, PositionGraph>, &BTreeSet<EdgeId>, &Path) + Sync + 'a;

    pub struct RelativeCovComponentFinder<'a> {
        rel_helper: RelativeCoverageHelper,
        checker: ComponentChecker,
        pictures: Option<(PathBuf, Box<RelativeComponentPictureWriter<'a>>)>,
        fail_count: AtomicU32,
        success_count: AtomicU32,
    }

    impl<'a> RelativeCovComponentFinder<'a> {
        pub fn new(
            flanking_cov: FlankingCoverage,
            min_coverage_gap: f64,
            length_bound: usize,
            tip_allowing_length_bound: usize,
            longest_connecting_path_bound: usize,
            max_coverage: f64,
            vertex_count_limit: usize,
        ) -> Self {
            assert!(tip_allowing_length_bound >= length_bound);
            Self {
                rel_helper: RelativeCoverageHelper::new(flanking_cov, min_coverage_gap),
                checker: ComponentChecker::new(
                    vertex_count_limit,
                    length_bound,
                    tip_allowing_length_bound,
                    longest_connecting_path_bound,
                    max_coverage,
                ),
                pictures: None,
                fail_count: AtomicU32::new(0),
                success_count: AtomicU32::new(0),
            }
        }

        pub fn with_picture_writer(
            mut self,
            directory: PathBuf,
            writer: Box<RelativeComponentPictureWriter<'a>>,
        ) -> io::Result<Self> {
            fs::create_dir_all(directory.join("success"))?;
            fs::create_dir_all(directory.join("fail"))?;
            self.pictures = Some((directory, writer));
            Ok(self)
        }

        fn visualize_nontrivial_component(&self, component: &Component<'_>, success: bool) {
            let Some((directory, writer)) = &self.pictures else {
                return;
            };
            if component.edges().len() <= 1 {
                return;
            }

            let graph = component.g();
            let vertices: BTreeSet<_> = component
                .edges()
                .iter()
                .flat_map(|&edge| [graph.edge_start(edge), graph.edge_end(edge)])
                .collect();
            let context = ComponentCloser::new(graph, 0)
                .close_component(&GraphComponent::from_vertices(graph, vertices, false, ""));
            let (label, index) = if success {
                (
                    "success",
                    self.success_count.fetch_add(1, Ordering::Relaxed),
                )
            } else {
                ("fail", self.fail_count.fetch_add(1, Ordering::Relaxed))
            };
            writer(
                &context,
                component.edges(),
                &directory.join(label).join(format!("{index}.dot")),
            );
        }

        pub fn find<'graph>(
            &self,
            graph: &'graph PositionGraph,
            edge: EdgeId,
        ) -> Option<Component<'graph>> {
            let vertex = graph.edge_start(edge);
            if graph.is_dead_start(vertex) || graph.outgoing_edge_count(vertex) < 2 {
                return None;
            }

            let local_cov = self.rel_helper.local_coverage(graph, edge, vertex);
            if !self
                .rel_helper
                .any_highly_covered_on_both_sides(graph, vertex, local_cov)
            {
                return None;
            }
            let mut searcher =
                InnerComponentSearcher::new(graph, &self.rel_helper, &self.checker, edge);
            if searcher.find_component() {
                return Some(searcher.component);
            }

            self.visualize_nontrivial_component(searcher.component(), false);
            None
        }
    }
}

use component_remover::{RelativeComponentPictureWriter, RelativeCovComponentFinder};

pub struct RelativeCoverageComponentRemover<'a> {
    base: PersistentProcessingAlgorithm<EdgeId, u64>,
    finder: RelativeCovComponentFinder<'a>,
    chunks: ParallelChunks,
    removal_handler: Option<Box<ComponentRemovalHandler<'a>>>,
}

impl<'a> RelativeCoverageComponentRemover<'a> {
    pub fn new(
        graph: &mut Graph,
        chunks: impl Into<ParallelChunks>,
        flanking_cov: FlankingCoverage,
        min_coverage_gap: f64,
        length_bound: usize,
        tip_allowing_length_bound: usize,
        longest_connecting_path_bound: usize,
        max_coverage: f64,
        removal_handler: Option<Box<ComponentRemovalHandler<'a>>>,
        vertex_count_limit: usize,
    ) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(
                graph,
                false,
                CoverageComparator::priority,
                false,
            ),
            finder: RelativeCovComponentFinder::new(
                flanking_cov,
                min_coverage_gap,
                length_bound,
                tip_allowing_length_bound,
                longest_connecting_path_bound,
                max_coverage,
                vertex_count_limit,
            ),
            chunks,
            removal_handler,
        }
    }

    pub fn with_picture_writer(
        mut self,
        directory: std::path::PathBuf,
        writer: Box<RelativeComponentPictureWriter<'a>>,
    ) -> std::io::Result<Self> {
        self.finder = self.finder.with_picture_writer(directory, writer)?;
        Ok(self)
    }

    fn process(
        graph: &mut Graph,
        edge: EdgeId,
        finder: &RelativeCovComponentFinder<'_>,
        handler: Option<&mut ComponentRemovalHandler<'_>>,
    ) -> bool {
        let Some(component) = finder.find(graph, edge) else {
            return false;
        };
        assert!(!component.edges.is_empty());
        let edges = component.edges;
        ComponentRemover::new(graph, handler).delete_component(edges, true);
        true
    }
}

impl PersistentAlgorithmBase for RelativeCoverageComponentRemover<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let finder = &self.finder;
        let candidates = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, edge| finder.find(graph, edge).is_some(),
            self.chunks,
        );
        let handler = &mut self.removal_handler;
        self.base.run(
            graph,
            &candidates,
            &mut |graph: &mut Graph, edge| {
                Self::process(graph, edge, finder, handler.as_deref_mut())
            },
            force_primary_launch,
            iter_run_progress,
        )
    }
}
