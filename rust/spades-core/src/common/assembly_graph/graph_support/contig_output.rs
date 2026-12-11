// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::io::{
    append_suffix,
    reads::{
        header_naming::make_contig_id_with_coverage,
        osequencestream::{FastaWriter, OSequenceStreamCov},
    },
};

pub fn output_edge_sequences(graph: &Graph, output: &Path) -> io::Result<()> {
    let mut stream = OSequenceStreamCov::new(append_suffix(output, ".fasta"))?;
    for edge in graph.canonical_edges() {
        stream.set_coverage(graph.coverage(edge));
        stream.write_sequence(graph.edge_nucls(edge))?;
    }
    stream.close()
}

pub fn output_edges_by_id(graph: &Graph, output: &Path) -> io::Result<()> {
    let mut stream = BufWriter::new(File::create(append_suffix(output, ".fasta"))?);
    for edge in graph.canonical_edges() {
        let sequence = graph.edge_nucls(edge).str();
        let name = make_contig_id_with_coverage(
            edge.int_id() as usize,
            sequence.len(),
            graph.coverage(edge),
            "EDGE",
        );
        FastaWriter::write_named(&mut stream, name.as_bytes(), sequence.as_bytes())?;
    }
    stream.flush()
}
