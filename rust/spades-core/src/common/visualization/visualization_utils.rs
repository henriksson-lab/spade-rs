// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::assembly_graph::{
    components::{
        component_filters::{ComponentSizeFilter, SmallComponentFilter},
        graph_component::{ComponentGraph, GraphComponent},
        splitters::{
            CollectingSplitterWrapper, CondensingSplitterWrapper, GraphSplitter,
            PathNeighbourhoodFinder, edge_neighborhood, long_edges_exclusive_splitter,
            reliable_splitter_along_path,
        },
    },
    core::{
        basic_graph_stats::GraphStatistics,
        graph::{EdgeId, Graph, VertexId},
    },
    handlers::edges_position_handler::EdgesPositionHandler,
};

use super::{
    graph_colorer::{
        BorderDecorator, CompositeEdgeColorer, GraphColorer, SetColorer, SinkSourceDecorator,
        default_colorer,
    },
    graph_labeler::{
        CompositeLabeler, CoverageGraphLabeler, DefaultLabeler, GraphLabeler, StrGraphLabeler,
    },
    printing_parameter_storage::ParameterStorage,
    vertex_linker::EmptyGraphLinker,
    visualizers::{ComponentVisualizer, SplittingGraphVisualizer},
};

struct ColorFunctions<V, E> {
    vertex: V,
    edge: E,
}

impl<V, E> GraphColorer for ColorFunctions<V, E>
where
    V: Fn(VertexId) -> String,
    E: Fn(EdgeId) -> String,
{
    fn vertex_color(&self, vertex: VertexId) -> String {
        (self.vertex)(vertex)
    }

    fn edge_color(&self, edge: EdgeId) -> String {
        (self.edge)(edge)
    }
}

struct EdgeColorer<'a>(&'a dyn GraphColorer);

impl ParameterStorage<EdgeId, String> for EdgeColorer<'_> {
    fn get_value(&self, edge: EdgeId) -> String {
        self.0.edge_color(edge)
    }
}

pub fn write_component(
    component: &GraphComponent<'_>,
    filename: &Path,
    edge_colorer: impl Fn(EdgeId) -> String,
    positions: Option<&EdgesPositionHandler>,
) -> io::Result<()> {
    write_component_with_style(
        component,
        filename,
        true,
        |vertex| {
            if component.is_border(vertex) {
                "yellow"
            } else {
                "white"
            }
        },
        edge_colorer,
        positions,
    )
}

pub fn write_component_with_style(
    component: &GraphComponent<'_>,
    filename: &Path,
    paired: bool,
    vertex_colorer: impl Fn(VertexId) -> &'static str,
    edge_colorer: impl Fn(EdgeId) -> String,
    positions: Option<&EdgesPositionHandler>,
) -> io::Result<()> {
    let colorer = ColorFunctions {
        vertex: |vertex| vertex_colorer(vertex).to_owned(),
        edge: edge_colorer,
    };
    let labeler = DefaultLabeler::new(component.g(), positions);
    write_component_picture(component, filename, paired, &colorer, &labeler)
}

fn write_component_picture<G: ComponentGraph>(
    component: &GraphComponent<'_, G>,
    filename: &Path,
    paired: bool,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(filename)?);
    ComponentVisualizer::new(component.g(), paired).visualize(
        component,
        &mut output,
        labeler,
        colorer,
        &EmptyGraphLinker,
    )?;
    output.flush()
}

pub fn write_labeled_component<G: ComponentGraph>(
    component: &GraphComponent<'_, G>,
    filename: &Path,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
) -> io::Result<()> {
    let colorer = BorderDecorator::new(component, colorer);
    write_component_picture(component, filename, true, &colorer, labeler)
}

pub fn write_component_sinks_sources<G: ComponentGraph>(
    component: &GraphComponent<'_, G>,
    filename: &Path,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
) -> io::Result<()> {
    let colorer = SinkSourceDecorator::new(component, colorer);
    write_component_picture(component, filename, true, &colorer, labeler)
}

pub fn write_simple_component<G: ComponentGraph>(
    component: &GraphComponent<'_, G>,
    filename: &Path,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
) -> io::Result<()> {
    write_component_picture(component, filename, false, colorer, labeler)
}

pub fn write_components<'g, G: ComponentGraph + 'g>(
    graph: &'g G,
    prefix: &Path,
    inner: impl GraphSplitter<'g, G>,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
) -> io::Result<usize> {
    let mut splitter = CollectingSplitterWrapper::new(inner, SmallComponentFilter::new(3));
    SplittingGraphVisualizer::new(
        graph,
        labeler,
        colorer,
        &EmptyGraphLinker,
        true,
        SplittingGraphVisualizer::<G>::DEFAULT_MAX_COMPONENT_NUMBER,
    )
    .split_and_visualize(&mut splitter, prefix)
}

pub fn write_size_limited_components<'g, G: ComponentGraph + GraphStatistics + 'g>(
    graph: &'g G,
    prefix: &Path,
    inner: impl GraphSplitter<'g, G>,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
    min_component_size: usize,
    max_component_size: usize,
    max_components: usize,
) -> io::Result<usize> {
    let filter = ComponentSizeFilter::new(1_000_000_000, min_component_size, max_component_size);
    let mut splitter = CollectingSplitterWrapper::new(inner, filter);
    SplittingGraphVisualizer::new(
        graph,
        labeler,
        colorer,
        &EmptyGraphLinker,
        false,
        max_components,
    )
    .split_and_visualize(&mut splitter, prefix)
}

pub fn draw_components_of_short_edges(
    graph: &Graph,
    output_dir: &Path,
    min_length: usize,
    sinks: usize,
    sources: usize,
) -> io::Result<()> {
    let pictures = output_dir.join(format!("{min_length}_{sinks}_{sources}_pics_polymorphic"));
    fs::create_dir_all(&pictures)?;

    let strand = StrGraphLabeler::new(graph);
    let coverage = CoverageGraphLabeler::new(graph);
    let labeler = CompositeLabeler::new([&strand as &dyn GraphLabeler, &coverage]);
    let colorer = default_colorer();

    let mut splitter = long_edges_exclusive_splitter(min_length);
    while let Some(component) = splitter.next(graph.view().core()) {
        if component.v_size() > 3
            && component.exits().len() == sinks
            && component.entrances().len() == sources
            && component
                .entrances()
                .iter()
                .all(|&vertex| graph.incoming_edge_count(vertex) == 1)
            && component
                .exits()
                .iter()
                .all(|&vertex| graph.outgoing_edge_count(vertex) == 1)
        {
            let id = component
                .vertices()
                .first()
                .expect("nonempty component")
                .int_id();
            write_component_sinks_sources(
                &component,
                &pictures.join(format!("{id}.dot")),
                &colorer,
                &labeler,
            )?;
        }
    }
    Ok(())
}

pub fn write_components_along_path(
    graph: &Graph,
    path: &[EdgeId],
    prefix: &Path,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
    color_path: bool,
) -> io::Result<usize> {
    let mut edges = CompositeEdgeColorer::new("black");
    edges.add_colorer(EdgeColorer(colorer));
    if color_path {
        edges.add_colorer(SetColorer::new(path.iter().copied(), "green"));
    }
    let path_colorer = ColorFunctions {
        vertex: |vertex| colorer.vertex_color(vertex),
        edge: |edge| edges.get_value(edge),
    };
    let inner = reliable_splitter_along_path(
        graph,
        path,
        PathNeighbourhoodFinder::<Graph>::DEFAULT_EDGE_LENGTH_BOUND,
        PathNeighbourhoodFinder::<Graph>::DEFAULT_MAX_SIZE,
        PathNeighbourhoodFinder::<Graph>::DEFAULT_MAX_DEPTH,
    );
    let splitter = CondensingSplitterWrapper::new(inner, SmallComponentFilter::new(3));
    write_components(graph, prefix, splitter, &path_colorer, labeler)
}

pub struct LocalityPrintingRh<'a> {
    labeler: &'a dyn GraphLabeler,
    colorer: &'a dyn GraphColorer,
    output_folder: &'a Path,
}

impl<'a> LocalityPrintingRh<'a> {
    pub fn new(
        labeler: &'a dyn GraphLabeler,
        colorer: &'a dyn GraphColorer,
        output_folder: &'a Path,
    ) -> Self {
        Self {
            labeler,
            colorer,
            output_folder,
        }
    }

    pub fn handle_delete<G: ComponentGraph + GraphStatistics>(
        &self,
        graph: &G,
        edge: EdgeId,
        add_label: &str,
    ) -> io::Result<()> {
        let mut edges = CompositeEdgeColorer::new("black");
        edges.add_colorer(EdgeColorer(self.colorer));
        edges.add_colorer(SetColorer::new([edge], "green"));
        let colorer = ColorFunctions {
            vertex: |vertex| self.colorer.vertex_color(vertex),
            edge: |edge| edges.get_value(edge),
        };
        let filename = self
            .output_folder
            .join(format!("edge_{}{add_label}.dot", edge.int_id()));
        let component = edge_neighborhood(graph, edge, 50, 250);
        write_labeled_component(&component, &filename, &colorer, self.labeler)
    }
}
