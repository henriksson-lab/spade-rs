// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

use crate::common::{
    assembly_graph::{
        components::{
            graph_component::{ComponentGraph, GraphComponent},
            splitters::GraphSplitter,
        },
        core::graph::Graph,
    },
    io::append_suffix,
};

use super::{
    graph_colorer::{BorderDecorator, GraphColorer},
    graph_labeler::GraphLabeler,
    graph_printer::{GraphPrinter, PairedGraphPrinter, SingleGraphPrinter},
    vertex_linker::VertexLinker,
};

pub struct ComponentVisualizer<'g, G = Graph> {
    graph: &'g G,
    paired: bool,
}

impl<'g, G: ComponentGraph> ComponentVisualizer<'g, G> {
    pub fn new(graph: &'g G, paired: bool) -> Self {
        Self { graph, paired }
    }

    fn visualize_with_printer(
        component: &GraphComponent<'_, G>,
        printer: &mut impl GraphPrinter,
    ) -> io::Result<()> {
        printer.open()?;
        printer.add_vertices(component.vertex_iter())?;
        printer.add_edges(component.edge_iter())?;
        printer.close()
    }

    pub fn visualize(
        &self,
        component: &GraphComponent<'_, G>,
        output: &mut dyn Write,
        labeler: &dyn GraphLabeler,
        colorer: &dyn GraphColorer,
        linker: &dyn VertexLinker,
    ) -> io::Result<()> {
        if self.paired {
            Self::visualize_with_printer(
                component,
                &mut PairedGraphPrinter::new(self.graph, output, labeler, colorer, linker),
            )
        } else {
            Self::visualize_with_printer(
                component,
                &mut SingleGraphPrinter::new(self.graph, output, labeler, colorer, linker),
            )
        }
    }

    pub fn visualize_graph(
        &self,
        output: &mut dyn Write,
        labeler: &dyn GraphLabeler,
        colorer: &dyn GraphColorer,
        linker: &dyn VertexLinker,
    ) -> io::Result<()> {
        self.visualize(
            &GraphComponent::whole_graph(self.graph, ""),
            output,
            labeler,
            colorer,
            linker,
        )
    }
}

pub trait ComponentNameGenerator<G: ComponentGraph> {
    fn component_name(&mut self, component: &GraphComponent<'_, G>) -> String;
}

pub struct SimpleCountingComponentNameGenerator {
    name: String,
    extension: String,
    count: usize,
}

impl SimpleCountingComponentNameGenerator {
    pub fn new(name: impl Into<String>, extension: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            extension: extension.into(),
            count: 0,
        }
    }

    fn next_name(&mut self, name: &str) -> String {
        self.count += 1;
        if name.is_empty() {
            format!("{}_{}", self.name, self.count)
        } else {
            format!("{}_{}_{name}", self.name, self.count)
        }
    }
}

impl<G: ComponentGraph> ComponentNameGenerator<G> for SimpleCountingComponentNameGenerator {
    fn component_name(&mut self, component: &GraphComponent<'_, G>) -> String {
        let name = self.next_name(component.name());
        format!("{name}.{}", self.extension)
    }
}

pub struct CountingSizeComponentNameGenerator {
    names: SimpleCountingComponentNameGenerator,
}

impl CountingSizeComponentNameGenerator {
    pub fn new(name: impl Into<String>, extension: impl Into<String>) -> Self {
        Self {
            names: SimpleCountingComponentNameGenerator::new(name, extension),
        }
    }
}

impl<G: ComponentGraph> ComponentNameGenerator<G> for CountingSizeComponentNameGenerator {
    fn component_name(&mut self, component: &GraphComponent<'_, G>) -> String {
        let name = self.names.next_name(component.name());
        format!(
            "{name}_size_{}.{}",
            component.v_size(),
            self.names.extension
        )
    }
}

pub struct SplittingGraphVisualizer<'a, 'g, G = Graph> {
    graph: &'g G,
    labeler: &'a dyn GraphLabeler,
    colorer: &'a dyn GraphColorer,
    linker: &'a dyn VertexLinker,
    paired: bool,
    max_component_number: usize,
}

impl<'a, 'g, G: ComponentGraph + 'g> SplittingGraphVisualizer<'a, 'g, G> {
    pub const DEFAULT_MAX_COMPONENT_NUMBER: usize = 500;

    pub fn new(
        graph: &'g G,
        labeler: &'a dyn GraphLabeler,
        colorer: &'a dyn GraphColorer,
        linker: &'a dyn VertexLinker,
        paired: bool,
        max_component_number: usize,
    ) -> Self {
        Self {
            graph,
            labeler,
            colorer,
            linker,
            paired,
            max_component_number,
        }
    }

    fn component_filename(
        count: usize,
        prefix: &Path,
        component: &GraphComponent<'_, G>,
    ) -> PathBuf {
        let name = component.name();
        let suffix = if name.is_empty() {
            format!("{count}.dot")
        } else {
            format!("{count}graph_{name}.dot")
        };
        append_suffix(prefix, &suffix)
    }

    pub fn split_and_visualize(
        &self,
        splitter: &mut impl GraphSplitter<'g, G>,
        prefix: &Path,
    ) -> io::Result<usize> {
        let visualizer = ComponentVisualizer::new(self.graph, self.paired);
        let mut count = 0;
        while splitter.has_next() && count <= self.max_component_number {
            count += 1;
            let component = splitter.next();
            let colorer = BorderDecorator::new(&component, self.colorer);
            let filename = Self::component_filename(count, prefix, &component);
            let mut output = BufWriter::new(File::create(filename)?);
            visualizer.visualize(&component, &mut output, self.labeler, &colorer, self.linker)?;
            output.flush()?;
        }
        Ok(count)
    }
}
