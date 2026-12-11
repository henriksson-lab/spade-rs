// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::{
    assembly_graph::core::graph::Graph,
    auxiliary_graphs::scaffold_graph::{
        scaffold_graph::{ScaffoldEdge, ScaffoldGraph},
        scaffold_vertex::ScaffoldVertex,
        scaffold_vertex_index::SimpleScaffoldVertexIndexInfoExtractor,
        scaffold_vertex_index_builder::{
            ConstTailThresholdGetter, SimpleScaffoldVertexIndexBuilderHelper,
        },
    },
    barcode_index::{
        barcode_index::BarcodeId, barcode_info_extractor::FrameBarcodeIndexInfoExtractor,
    },
    io::utils::id_mapper::IdMapper,
    modules::path_extend::{
        read_cloud_path_extend::scaffold_graph_construction::read_cloud_connection_conditions::TrivialBarcodeScoreFunction,
        scaffolder2015::scaffold_graph_constructor::{
            ScaffoldGraphConstructor, ScaffoldVertexPairChunk, ScoreFunctionGraphConstructor,
        },
    },
};

pub type ReverseBarcodeIndex = BTreeMap<BarcodeId, BTreeSet<ScaffoldVertex>>;

pub struct LinkIndexGraphConstructor<'a, 'g> {
    graph: &'g Graph,
    barcodes: &'a FrameBarcodeIndexInfoExtractor<'g>,
    score_threshold: f64,
    tail_threshold: usize,
    length_threshold: usize,
    count_threshold: usize,
    max_threads: usize,
}

impl<'a, 'g> LinkIndexGraphConstructor<'a, 'g> {
    pub fn new(
        graph: &'g Graph,
        barcodes: &'a FrameBarcodeIndexInfoExtractor<'g>,
        score_threshold: f64,
        tail_threshold: usize,
        length_threshold: usize,
        count_threshold: usize,
        max_threads: usize,
    ) -> Self {
        Self {
            graph,
            barcodes,
            score_threshold,
            tail_threshold,
            length_threshold,
            count_threshold,
            max_threads,
        }
    }

    pub fn construct_graph(&self) -> ScaffoldGraph<'g> {
        let vertices: Vec<_> = self.graph.edges().map(ScaffoldVertex::from).collect();
        let scorer = self.construct_score_function();
        let score = |edge: &ScaffoldEdge| scorer.get_score(edge);
        let chunks: Vec<_> = vertices
            .iter()
            .map(|vertex| ScaffoldVertexPairChunk::new(vertex.clone(), vertices.iter().cloned()))
            .collect();
        eprintln!("Setting score index threshold to {}", self.score_threshold);
        eprintln!("{} chunks", chunks.len());
        ScoreFunctionGraphConstructor::new(
            self.graph,
            chunks,
            &score,
            self.score_threshold,
            self.max_threads,
        )
        .construct()
    }

    pub fn construct_score_function(&self) -> TrivialBarcodeScoreFunction {
        let vertices = self.graph.edges().map(ScaffoldVertex::from);
        let index = SimpleScaffoldVertexIndexBuilderHelper::construct_scaffold_vertex_index(
            self.graph,
            self.barcodes,
            &ConstTailThresholdGetter(self.tail_threshold),
            self.count_threshold,
            self.length_threshold,
            vertices,
        );
        TrivialBarcodeScoreFunction::new(SimpleScaffoldVertexIndexInfoExtractor::new(index))
    }
}

pub struct ScaffoldGraphSerializer<'a, 'g> {
    graph: &'g Graph,
    names: &'a IdMapper<String>,
}

impl<'a, 'g> ScaffoldGraphSerializer<'a, 'g> {
    pub fn new(graph: &'g Graph, names: &'a IdMapper<String>) -> Self {
        Self { graph, names }
    }

    pub fn read_graph(&self, path: &Path) -> io::Result<ScaffoldGraph<'g>> {
        let mut graph = ScaffoldGraph::new(self.graph);
        let mut vertices = BTreeMap::new();
        for edge in self.graph.canonical_edges() {
            let name = self.names[edge.int_id() as usize].as_str();
            let vertex = ScaffoldVertex::from(edge);
            let opposite = ScaffoldVertex::from(self.graph.conjugate_edge(edge));
            vertices.insert(name.to_owned(), vertex.clone());
            vertices.insert(format!("{name}'"), opposite);
            graph.add_vertex(vertex);
        }
        let input = fs::read_to_string(path)?;
        let mut fields = input.split_whitespace();
        let size: usize = fields
            .next()
            .and_then(|field| field.parse().ok())
            .ok_or_else(invalid_scaffold_graph)?;
        let mut used = BTreeSet::new();
        for _ in 0..size {
            let first = fields
                .next()
                .and_then(|name| vertices.get(name))
                .ok_or_else(invalid_scaffold_graph)?;
            let second = fields
                .next()
                .and_then(|name| vertices.get(name))
                .ok_or_else(invalid_scaffold_graph)?;
            let weight = fields
                .next()
                .and_then(|field| field.parse().ok())
                .ok_or_else(invalid_scaffold_graph)?;
            if used.insert((first, second)) {
                graph.add_edge_simple(ScaffoldEdge::new(
                    first.clone(),
                    second.clone(),
                    0,
                    weight,
                    0,
                ));
            }
        }
        Ok(graph)
    }

    pub fn write_graph(&self, graph: &ScaffoldGraph<'_>, path: &Path) -> io::Result<()> {
        let mut output = BufWriter::new(File::create(path)?);
        writeln!(output, "{}", graph.edge_count())?;
        for edge in graph.edges() {
            writeln!(
                output,
                "{}\t{}\t{}",
                self.names[edge.get_start().int_id() as usize],
                self.names[edge.get_end().int_id() as usize],
                edge.get_weight(),
            )?;
        }
        output.flush()
    }
}

fn invalid_scaffold_graph() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid scaffold graph record")
}

pub fn get_tell_seq_scaffold_graph<'a, 'g>(
    graph: &'g Graph,
    barcodes: &'a FrameBarcodeIndexInfoExtractor<'g>,
    score_threshold: f64,
    length_threshold: usize,
    tail_threshold: usize,
    count_threshold: usize,
    max_threads: usize,
    bin_load: bool,
    debug: bool,
    output_directory: &Path,
    names: &IdMapper<String>,
) -> io::Result<ScaffoldGraph<'g>> {
    let path = output_directory.join("tellseq_links.scg");
    let serializer = ScaffoldGraphSerializer::new(graph, names);
    let result = if bin_load && path.try_exists()? {
        eprintln!("Reading scaffold graph from {}", path.display());
        serializer.read_graph(&path)?
    } else {
        eprintln!("Constructing scaffold graph");
        LinkIndexGraphConstructor::new(
            graph,
            barcodes,
            score_threshold,
            tail_threshold,
            length_threshold,
            count_threshold,
            max_threads,
        )
        .construct_graph()
    };
    eprintln!(
        "{} vertices and {} edges in scaffold graph",
        result.vertex_count(),
        result.edge_count()
    );
    if debug {
        serializer.write_graph(&result, &path)?;
    }
    Ok(result)
}
