// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::{
    assembly_graph::{
        core::graph::Graph,
        paths::{
            bidirectional_path::BidirectionalPath,
            bidirectional_path_container::PathContainer,
            bidirectional_path_io::{
                bidirectional_path_output::{ContigWriter, GfaPathWriter, Version},
                io_support::DefaultContigNameGenerator,
            },
        },
    },
    io::utils::id_mapper::IdMapper,
};

use super::graph_resolver::GraphResolverInfo;

pub struct TransformedGraphIo<'a> {
    names: &'a IdMapper<String>,
}

impl<'a> TransformedGraphIo<'a> {
    pub fn new(names: &'a IdMapper<String>) -> Self {
        Self { names }
    }

    pub fn print_graph(
        &self,
        graph: &Graph,
        resolver_info: &GraphResolverInfo,
        output_base: &Path,
    ) -> io::Result<()> {
        let mut output = BufWriter::new(File::create(output_base.join("resolved_graph.gfa"))?);
        GfaPathWriter::new(graph, &mut output, Version::GfaV12)
            .write_segments_and_links("SPAdes", super::PACKAGE_VERSION.trim())?;
        output.flush()?;

        let core = graph.view().core();
        let mut edges = PathContainer::new();
        for edge in graph.canonical_edges() {
            edges.create(core, BidirectionalPath::from_edge(core, edge));
        }
        let fasta = output_base.join("resolved_edges.fasta");
        eprintln!("Outputting edges to {}", fasta.display());
        ContigWriter::new(graph, DefaultContigNameGenerator).output_paths_to_file(&edges, fasta)?;

        let mut edge_output = BufWriter::new(File::create(output_base.join("edge_transform.tsv"))?);
        writeln!(edge_output, "Original edge id\tResolved graph edge id")?;
        for (&edge, &transformed) in &resolver_info.original_edge_to_transformed {
            writeln!(
                edge_output,
                "{}\t{}",
                self.names[edge.int_id() as usize],
                transformed.int_id()
            )?;
        }
        edge_output.flush()
    }
}
