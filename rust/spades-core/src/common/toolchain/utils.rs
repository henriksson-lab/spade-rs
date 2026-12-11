// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::path::Path;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::io::binary::{basic::BasicGraphIo, graph_pack::BasePackIo, io_base::IoBase};
use crate::common::io::graph::gfa_reader::GfaReader;
use crate::common::io::utils::id_mapper::IdMapper;
use crate::common::pipeline::graph_pack::GraphPack;

fn is_gfa(filename: &Path) -> bool {
    filename.extension().is_some_and(|ext| ext == "gfa")
}

pub fn load_graph_from_gfa(graph: &mut Graph, filename: &Path) -> io::Result<IdMapper<String>> {
    let mut reader = GfaReader::new(filename);
    let mut mapper = IdMapper::default();
    let expected_k = graph.k();
    let k = reader.to_graph(graph, Some(&mut mapper))?;
    if k == u32::MAX {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to determine GFA k-mer length",
        ));
    }
    if k % 2 == 0 || k != expected_k {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "GFA k-mer length {k} must be odd and match the configured k-mer length {expected_k}"
            ),
        ));
    }
    Ok(mapper)
}

pub fn load_graph_pack(
    pack: &mut GraphPack,
    filename: &Path,
) -> io::Result<Option<IdMapper<String>>> {
    if is_gfa(filename) {
        return load_graph_from_gfa(&mut pack.graph, filename).map(Some);
    }
    BasePackIo::default().load(filename, pack)?;
    Ok(None)
}

pub fn load_base_graph(graph: &mut Graph, filename: &Path) -> io::Result<Option<IdMapper<String>>> {
    if is_gfa(filename) {
        return load_graph_from_gfa(graph, filename).map(Some);
    }
    BasicGraphIo::default().load(filename, graph)?;
    Ok(None)
}
