// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    collections::BTreeMap,
    fmt::Write as _,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::{
    assembly_graph::{
        core::graph::{EdgeId, Graph},
        paths::bidirectional_path_container::PathContainer,
        stats::picture_dump::default_colorer as reference_colorer,
    },
    pipeline::graph_pack::GraphPack,
    visualization::{
        graph_colorer::{CompositeGraphColorer, GraphColorer, default_colorer},
        graph_labeler::{
            CompositeLabeler, CoverageGraphLabeler, EdgePosGraphLabeler, GraphLabeler,
            StrGraphLabeler,
        },
        vertex_linker::EmptyGraphLinker,
        visualizers::ComponentVisualizer,
    },
};

pub struct PathGraphLabeler {
    labels: BTreeMap<EdgeId, String>,
}

impl PathGraphLabeler {
    pub fn new(paths: &PathContainer) -> Self {
        let mut labels = BTreeMap::<_, String>::new();
        for (path, conjugate) in paths {
            for orientation in [path, conjugate] {
                for (offset, edge) in orientation.iter().enumerate() {
                    let label = labels.entry(edge).or_default();
                    if !label.is_empty() {
                        label.push_str(", ");
                    }
                    write!(label, "({} : {offset})", orientation.get_id())
                        .expect("formatting a string is infallible");
                }
            }
        }
        Self { labels }
    }
}

impl GraphLabeler for PathGraphLabeler {
    fn edge_label(&self, edge: EdgeId) -> String {
        self.labels.get(&edge).cloned().unwrap_or_default()
    }
}

pub struct PathVisualizer {
    write_length: bool,
    write_pos: bool,
}

impl Default for PathVisualizer {
    fn default() -> Self {
        Self {
            write_length: true,
            write_pos: true,
        }
    }
}

impl PathVisualizer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn write_graph_with_paths_simple(
        &self,
        pack: &GraphPack,
        file_name: &Path,
        graph_name: &str,
        paths: &PathContainer,
    ) -> io::Result<()> {
        let graph = &pack.graph;
        let standard = StrGraphLabeler::new(graph);
        let coverage = CoverageGraphLabeler::new(graph);
        let path_labels = PathGraphLabeler::new(paths);
        let positions = EdgePosGraphLabeler::new(&pack.edge_positions);
        let labels = CompositeLabeler::new([
            &standard as &dyn GraphLabeler,
            &coverage,
            &path_labels,
            &positions,
        ]);
        self.visualize(
            graph,
            file_name,
            graph_name,
            &labels,
            &default_graph_pack_colorer(pack),
        )
    }

    pub fn write_graph_simple(
        &self,
        pack: &GraphPack,
        file_name: &Path,
        graph_name: &str,
    ) -> io::Result<()> {
        let graph = &pack.graph;
        let standard = StrGraphLabeler::new(graph);
        let coverage = CoverageGraphLabeler::new(graph);
        let positions = EdgePosGraphLabeler::new(&pack.edge_positions);
        let labels = CompositeLabeler::new([&standard as &dyn GraphLabeler, &coverage, &positions]);
        self.visualize(
            graph,
            file_name,
            graph_name,
            &labels,
            &default_graph_pack_colorer(pack),
        )
    }

    pub fn write_graph_simple_from_graph(
        &self,
        graph: &Graph,
        file_name: &Path,
        graph_name: &str,
    ) -> io::Result<()> {
        let standard = StrGraphLabeler::new(graph);
        let coverage = CoverageGraphLabeler::new(graph);
        let labels = CompositeLabeler::new([&standard as &dyn GraphLabeler, &coverage]);
        self.visualize(graph, file_name, graph_name, &labels, &default_colorer())
    }

    fn visualize(
        &self,
        graph: &Graph,
        file_name: &Path,
        graph_name: &str,
        labeler: &dyn GraphLabeler,
        colorer: &dyn GraphColorer,
    ) -> io::Result<()> {
        eprintln!(
            "Visualizing graph {graph_name} to file {}",
            file_name.display()
        );
        let mut output = BufWriter::new(File::create(file_name)?);
        ComponentVisualizer::new(graph, false).visualize_graph(
            &mut output,
            labeler,
            colorer,
            &EmptyGraphLinker,
        )?;
        output.flush()?;
        eprintln!("Visualizing graph done");
        Ok(())
    }

    pub fn is_write_length(&self) -> bool {
        self.write_length
    }

    pub fn is_write_pos(&self) -> bool {
        self.write_pos
    }

    pub fn set_write_length(&mut self, write_length: bool) {
        self.write_length = write_length;
    }

    pub fn set_write_pos(&mut self, write_pos: bool) {
        self.write_pos = write_pos;
    }
}

fn default_graph_pack_colorer(pack: &GraphPack) -> CompositeGraphColorer<'static> {
    if pack.is_attached(pack.edge_index_handler()) {
        reference_colorer(pack)
    } else {
        default_colorer()
    }
}
