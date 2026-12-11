// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::{
    io::graph::gfa_reader::GfaReader,
    pipeline::stage::{AssemblyStage, SavesPolicy},
    stages::construction::ConstructionContext,
};

pub struct LoadGraph;

impl<C: ConstructionContext> AssemblyStage<C> for LoadGraph {
    fn name(&self) -> &str {
        "Load and prepare assembly graph"
    }

    fn id(&self) -> &str {
        "load_graph"
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        let path = context
            .launch_info()
            .dataset
            .reads
            .libraries()
            .iter()
            .find(|library| library.is_assembly_graph())
            .and_then(|library| library.single_reads().next())
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "expected a GFA assembly graph")
            })?
            .to_path_buf();

        let pack = context.graph_pack_mut();
        let k = GfaReader::new(path).to_graph(&mut pack.graph, None)?;
        if k == u32::MAX {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "failed to determine GFA k-mer length",
            ));
        }
        if k % 2 != 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("GFA k-mer length must be odd (k={k})"),
            ));
        }
        if k != pack.k() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "GFA k-mer length (k={k}) must match the configured k={}",
                    pack.k()
                ),
            ));
        }
        Ok(())
    }
}
