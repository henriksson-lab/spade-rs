// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph::Graph;

use super::coverage::CoverageIo;
use super::graph::GraphIo;
use super::io_base::IoBase;

/// A native graph checkpoint and its separate raw coverage index.
#[derive(Default)]
pub struct BasicGraphIo {
    graph: GraphIo,
    coverage: CoverageIo,
}

impl BasicGraphIo {
    pub fn bin_write<W: Write + ?Sized>(
        &mut self,
        stream: &mut W,
        graph: &Graph,
    ) -> io::Result<()> {
        self.graph.bin_write(stream, graph)?;
        self.coverage.bin_write(stream, graph)
    }

    pub fn bin_read<R: Read + ?Sized>(
        &mut self,
        stream: &mut R,
        graph: &mut Graph,
    ) -> io::Result<bool> {
        require_component(self.graph.bin_read(stream, graph)?, "graph")?;
        require_component(self.coverage.bin_read(stream, graph)?, "coverage")?;
        Ok(true)
    }
}

impl IoBase<Graph> for BasicGraphIo {
    fn save(&mut self, basename: &Path, graph: &Graph) -> io::Result<()> {
        self.graph.save(basename, graph)?;
        self.coverage.save(basename, graph)
    }

    fn load(&mut self, basename: &Path, graph: &mut Graph) -> io::Result<bool> {
        require_component(self.graph.load(basename, graph)?, "graph")?;
        require_component(self.coverage.load(basename, graph)?, "coverage")?;
        Ok(true)
    }
}

fn require_component(present: bool, name: &str) -> io::Result<()> {
    if present {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("missing checkpoint {name} component"),
        ))
    }
}
