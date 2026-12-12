// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use super::dominated_set_finder::DominatedSetFinder;
use crate::common::assembly_graph::components::graph_component::GraphComponent;
use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{Graph, VertexId};
use crate::common::assembly_graph::graph_support::edge_removal::{
    ComponentRemovalHandler, ComponentRemover,
};
use crate::common::assembly_graph::graph_support::parallel_processing::{
    ParallelChunks, ParallelInterestingElementFinder, PersistentAlgorithmBase,
    PersistentProcessingAlgorithm,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::math::xmath;

type Component<'a> = GraphComponent<'a, PositionGraph>;

pub struct ComplexTipFinder {
    relative_coverage_threshold: f64,
    edge_length_threshold: usize,
    max_path_length: usize,
}

impl ComplexTipFinder {
    pub fn new(relative_coverage: f64, max_edge_length: usize, max_path_length: usize) -> Self {
        Self {
            relative_coverage_threshold: if xmath::ge(relative_coverage, 0.0) {
                relative_coverage
            } else {
                f64::MAX
            },
            edge_length_threshold: max_edge_length,
            max_path_length,
        }
    }

    fn get_tip_coverage(component: &Component<'_>) -> f64 {
        component
            .edge_iter()
            .map(|edge| CoverageIndex.coverage(component.g(), edge))
            .fold(f64::MAX, f64::min)
    }

    fn get_outward_coverage(component: &Component<'_>) -> f64 {
        let graph = component.g();
        component
            .vertex_iter()
            .flat_map(|vertex| graph.incident_edges(vertex))
            .filter(|&edge| !component.contains_edge(edge))
            .map(|edge| CoverageIndex.coverage(graph, edge))
            .fold(0.0, f64::max)
    }

    fn get_relative_tip_coverage(component: &Component<'_>) -> f64 {
        Self::get_tip_coverage(component) / Self::get_outward_coverage(component)
    }

    fn component_check(&self, component: &Component<'_>) -> bool {
        if component.is_empty() || component.e_size() == 0 || component.v_size() == 2 {
            return false;
        }
        if component
            .edge_iter()
            .any(|edge| component.g().edge_length(edge) > self.edge_length_threshold)
        {
            return false;
        }
        !xmath::ge(
            Self::get_relative_tip_coverage(component),
            self.relative_coverage_threshold,
        )
    }

    pub fn find<'a>(&self, graph: &'a PositionGraph, vertex: VertexId) -> Component<'a> {
        let empty = Component::empty(graph, "");
        if !graph.is_dead_start(vertex) {
            return empty;
        }

        let mut finder = DominatedSetFinder::new(graph, vertex, self.max_path_length, usize::MAX);
        if !finder.fill_dominated() {
            return empty;
        }
        let dominated = finder.as_graph_component();
        let mut component_edges = dominated.edges().clone();
        for &exit in dominated.exits() {
            let current_path_length = finder.dominated()[&exit].end_pos;
            for edge in graph.outgoing_edges(exit) {
                if current_path_length.wrapping_add(graph.edge_length(edge)) > self.max_path_length
                {
                    return empty;
                }
                component_edges.insert(edge);
            }
        }
        let extended = Component::from_edges(graph, component_edges, false, "");
        if self.component_check(&extended) {
            extended
        } else {
            empty
        }
    }
}

pub type ComponentPictureWriter<'a> = dyn FnMut(&Component<'_>, &Path) + 'a;

pub struct ComplexTipClipper<'a> {
    base: PersistentProcessingAlgorithm<VertexId>,
    finder: ComplexTipFinder,
    chunks: ParallelChunks,
    pictures: Option<(PathBuf, Box<ComponentPictureWriter<'a>>)>,
    removal_handler: Option<Box<ComponentRemovalHandler<'a>>>,
}

impl<'a> ComplexTipClipper<'a> {
    pub fn new(
        graph: &mut Graph,
        relative_coverage: f64,
        max_edge_length: usize,
        max_path_length: usize,
        chunks: impl Into<ParallelChunks>,
        removal_handler: Option<Box<ComponentRemovalHandler<'a>>>,
    ) -> Self {
        let chunks = chunks.into();
        Self {
            base: PersistentProcessingAlgorithm::new(graph, false, |_, _| (), false),
            finder: ComplexTipFinder::new(relative_coverage, max_edge_length, max_path_length),
            chunks,
            pictures: None,
            removal_handler,
        }
    }

    pub fn with_picture_writer(
        mut self,
        directory: PathBuf,
        writer: Box<ComponentPictureWriter<'a>>,
    ) -> io::Result<Self> {
        match fs::create_dir(&directory) {
            Ok(()) => {}
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists && directory.is_dir() => {}
            Err(error) => return Err(error),
        }
        self.pictures = Some((directory, writer));
        Ok(self)
    }

    fn process(
        graph: &mut Graph,
        vertex: VertexId,
        finder: &ComplexTipFinder,
        pictures: &mut Option<(PathBuf, Box<ComponentPictureWriter<'_>>)>,
        handler: Option<&mut ComponentRemovalHandler<'_>>,
    ) -> bool {
        let component = finder.find(graph, vertex);
        if component.is_empty() {
            return false;
        }
        if let Some((directory, writer)) = pictures {
            writer(
                &component,
                &directory.join(format!("{}.dot", vertex.int_id())),
            );
        }
        assert!(component.e_size() > 0 && component.v_size() > 0);
        let edges = component.edges().clone();
        drop(component);
        ComponentRemover::new(graph, handler).delete_component(edges, true);
        true
    }
}

impl PersistentAlgorithmBase for ComplexTipClipper<'_> {
    fn run(
        &mut self,
        graph: &mut Graph,
        force_primary_launch: bool,
        iter_run_progress: f64,
    ) -> usize {
        let finder = &self.finder;
        let candidates = ParallelInterestingElementFinder::new(
            |graph: &PositionGraph, vertex| !finder.find(graph, vertex).is_empty(),
            self.chunks,
        );
        let pictures = &mut self.pictures;
        let handler = &mut self.removal_handler;
        self.base.run(
            graph,
            &candidates,
            &mut |graph: &mut Graph, vertex| {
                Self::process(graph, vertex, finder, pictures, handler.as_deref_mut())
            },
            force_primary_launch,
            iter_run_progress,
        )
    }
}
