// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::io::reads::osequencestream::FastaWriter;
use crate::common::io::utils::edge_namer::{CanonicalEdgeHelper, EdgeNamingF, basic_naming_f};

pub struct FastgWriter<'g, 'n> {
    graph: &'g Graph,
    filename: PathBuf,
    extended_namer: CanonicalEdgeHelper<'g, 'n>,
}

impl<'g> FastgWriter<'g, 'static> {
    pub fn new(graph: &'g Graph, filename: impl AsRef<Path>) -> Self {
        Self::with_naming(graph, filename, basic_naming_f("EDGE"))
    }
}

impl<'g, 'n> FastgWriter<'g, 'n> {
    pub fn with_naming(
        graph: &'g Graph,
        filename: impl AsRef<Path>,
        naming: EdgeNamingF<'n>,
    ) -> Self {
        Self {
            graph,
            filename: filename.as_ref().to_owned(),
            extended_namer: CanonicalEdgeHelper::with_orientations(graph, naming, "", "'"),
        }
    }

    pub fn write_segments_and_links(&self) -> io::Result<()> {
        let mut stream = BufWriter::new(File::create(&self.filename)?);
        for edge in self.graph.edges() {
            let next_ids = self
                .graph
                .outgoing_edges(self.graph.edge_end(edge))
                .map(|next| self.extended_namer.edge_orientation_string(next, ""))
                .collect();
            let id = self.extended_namer.edge_orientation_string(edge, "");
            FastaWriter::write_named(
                &mut stream,
                form_header(id, next_ids).as_bytes(),
                self.graph.edge_nucls(edge).str().as_bytes(),
            )?;
        }
        stream.flush()
    }
}

fn form_header(mut id: String, next_ids: BTreeSet<String>) -> String {
    for (index, next) in next_ids.into_iter().enumerate() {
        id.push(if index == 0 { ':' } else { ',' });
        id.push_str(&next);
    }
    id.push(';');
    id
}
