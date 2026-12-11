// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;

use crate::common::assembly_graph::{
    components::graph_component::{ComponentGraph, GraphComponent},
    core::graph::{EdgeId, Graph, VertexId},
};

use super::printing_parameter_storage::{MapParameterStorage, ParameterStorage};

pub trait ElementColorer<Element>: ParameterStorage<Element, String> {
    fn colored_with(
        &self,
        elements: impl IntoIterator<Item = Element>,
        color: &str,
    ) -> BTreeSet<Element>
    where
        Element: Copy + Ord,
        Self: Sized,
    {
        elements
            .into_iter()
            .filter(|&element| self.get_value(element) == color)
            .collect()
    }
}

impl<Element, T: ParameterStorage<Element, String>> ElementColorer<Element> for T {}

pub type MapColorer<Element> = MapParameterStorage<Element, String>;

pub struct FixedColorer<Element> {
    map: MapColorer<Element>,
}

impl<Element: Ord> FixedColorer<Element> {
    pub fn new(color: impl Into<String>) -> Self {
        Self {
            map: MapColorer::new(color.into()),
        }
    }
}

impl<Element: Ord> ParameterStorage<Element, String> for FixedColorer<Element> {
    fn get_value(&self, element: Element) -> String {
        self.map.get_value(element)
    }
}

pub struct SetColorer {
    map: MapColorer<EdgeId>,
}

impl SetColorer {
    pub fn new(edges: impl IntoIterator<Item = EdgeId>, color: impl Into<String>) -> Self {
        Self {
            map: MapColorer::from_elements(edges, color.into(), "black".to_owned()),
        }
    }
}

impl ParameterStorage<EdgeId, String> for SetColorer {
    fn get_value(&self, edge: EdgeId) -> String {
        self.map.get_value(edge)
    }
}

pub struct CompositeEdgeColorer<'a> {
    default_color: String,
    colorers: Vec<Box<dyn ElementColorer<EdgeId> + 'a>>,
}

impl<'a> CompositeEdgeColorer<'a> {
    pub fn new(default_color: impl Into<String>) -> Self {
        Self {
            default_color: default_color.into(),
            colorers: Vec::new(),
        }
    }

    pub fn add_colorer(&mut self, colorer: impl ElementColorer<EdgeId> + 'a) {
        self.colorers.push(Box::new(colorer));
    }

    pub fn pop_colorer(&mut self) -> Option<Box<dyn ElementColorer<EdgeId> + 'a>> {
        self.colorers.pop()
    }

    fn collect_colors(&self, edge: EdgeId) -> Vec<String> {
        let mut colors = vec![self.default_color.clone()];
        for colorer in &self.colorers {
            let next = colorer.get_value(edge);
            if !colors.contains(&next) {
                colors.push(next);
            }
        }
        colors
    }

    fn construct_color_string(&self, colors: &[String]) -> String {
        if colors.len() == 1 {
            self.default_color.clone()
        } else {
            colors[1..].join(":")
        }
    }
}

impl ParameterStorage<EdgeId, String> for CompositeEdgeColorer<'_> {
    fn get_value(&self, edge: EdgeId) -> String {
        self.construct_color_string(&self.collect_colors(edge))
    }
}

pub trait GraphColorer {
    fn vertex_color(&self, vertex: VertexId) -> String;
    fn edge_color(&self, edge: EdgeId) -> String;

    fn colored_vertices(
        &self,
        vertices: impl IntoIterator<Item = VertexId>,
        color: &str,
    ) -> BTreeSet<VertexId>
    where
        Self: Sized,
    {
        vertices
            .into_iter()
            .filter(|&vertex| self.vertex_color(vertex) == color)
            .collect()
    }

    fn colored_edges(
        &self,
        edges: impl IntoIterator<Item = EdgeId>,
        color: &str,
    ) -> BTreeSet<EdgeId>
    where
        Self: Sized,
    {
        edges
            .into_iter()
            .filter(|&edge| self.edge_color(edge) == color)
            .collect()
    }
}

pub struct DelegatingGraphColorer<'a> {
    inner: &'a dyn GraphColorer,
}

impl<'a> DelegatingGraphColorer<'a> {
    pub fn new(inner: &'a dyn GraphColorer) -> Self {
        Self { inner }
    }
}

impl GraphColorer for DelegatingGraphColorer<'_> {
    fn vertex_color(&self, vertex: VertexId) -> String {
        self.inner.vertex_color(vertex)
    }

    fn edge_color(&self, edge: EdgeId) -> String {
        self.inner.edge_color(edge)
    }
}

pub struct BorderDecorator<'a, 'g, G: ComponentGraph = Graph> {
    component: &'a GraphComponent<'g, G>,
    inner: &'a dyn GraphColorer,
    border_color: String,
}

impl<'a, 'g, G: ComponentGraph> BorderDecorator<'a, 'g, G> {
    pub fn new(component: &'a GraphComponent<'g, G>, inner: &'a dyn GraphColorer) -> Self {
        Self::with_color(component, inner, "yellow")
    }

    pub fn with_color(
        component: &'a GraphComponent<'g, G>,
        inner: &'a dyn GraphColorer,
        border_color: impl Into<String>,
    ) -> Self {
        Self {
            component,
            inner,
            border_color: border_color.into(),
        }
    }
}

impl<G: ComponentGraph> GraphColorer for BorderDecorator<'_, '_, G> {
    fn vertex_color(&self, vertex: VertexId) -> String {
        if self.component.is_border(vertex) {
            self.border_color.clone()
        } else {
            self.inner.vertex_color(vertex)
        }
    }

    fn edge_color(&self, edge: EdgeId) -> String {
        self.inner.edge_color(edge)
    }
}

pub struct SinkSourceDecorator<'a, 'g, G: ComponentGraph = Graph> {
    component: &'a GraphComponent<'g, G>,
    inner: &'a dyn GraphColorer,
    sink: String,
    source: String,
    sink_source: String,
}

impl<'a, 'g, G: ComponentGraph> SinkSourceDecorator<'a, 'g, G> {
    pub fn new(component: &'a GraphComponent<'g, G>, inner: &'a dyn GraphColorer) -> Self {
        Self::with_colors(component, inner, "red", "orange", "green")
    }

    pub fn with_colors(
        component: &'a GraphComponent<'g, G>,
        inner: &'a dyn GraphColorer,
        sink: impl Into<String>,
        source: impl Into<String>,
        sink_source: impl Into<String>,
    ) -> Self {
        Self {
            component,
            inner,
            sink: sink.into(),
            source: source.into(),
            sink_source: sink_source.into(),
        }
    }
}

impl<G: ComponentGraph> GraphColorer for SinkSourceDecorator<'_, '_, G> {
    fn vertex_color(&self, vertex: VertexId) -> String {
        match (
            self.component.exits().contains(&vertex),
            self.component.entrances().contains(&vertex),
        ) {
            (true, false) => self.sink.clone(),
            (false, true) => self.source.clone(),
            (true, true) => self.sink_source.clone(),
            (false, false) => self.inner.vertex_color(vertex),
        }
    }

    fn edge_color(&self, edge: EdgeId) -> String {
        self.inner.edge_color(edge)
    }
}

pub struct CompositeGraphColorer<'a> {
    vertices: Box<dyn ElementColorer<VertexId> + 'a>,
    edges: Box<dyn ElementColorer<EdgeId> + 'a>,
}

impl<'a> CompositeGraphColorer<'a> {
    pub fn new(
        vertices: impl ElementColorer<VertexId> + 'a,
        edges: impl ElementColorer<EdgeId> + 'a,
    ) -> Self {
        Self {
            vertices: Box::new(vertices),
            edges: Box::new(edges),
        }
    }
}

impl GraphColorer for CompositeGraphColorer<'_> {
    fn vertex_color(&self, vertex: VertexId) -> String {
        self.vertices.get_value(vertex)
    }

    fn edge_color(&self, edge: EdgeId) -> String {
        self.edges.get_value(edge)
    }
}

pub fn default_colorer() -> CompositeGraphColorer<'static> {
    default_colorer_with_edges(FixedColorer::new("black"))
}

pub fn default_colorer_with_edges<'a>(
    edge_colorer: impl ElementColorer<EdgeId> + 'a,
) -> CompositeGraphColorer<'a> {
    CompositeGraphColorer::new(FixedColorer::new("white"), edge_colorer)
}

pub fn default_colorer_with_paths(
    direct: impl IntoIterator<Item = EdgeId>,
    reverse: impl IntoIterator<Item = EdgeId>,
) -> CompositeGraphColorer<'static> {
    let mut edges = CompositeEdgeColorer::new("black");
    edges.add_colorer(SetColorer::new(direct, "red"));
    edges.add_colorer(SetColorer::new(reverse, "blue"));
    default_colorer_with_edges(edges)
}
