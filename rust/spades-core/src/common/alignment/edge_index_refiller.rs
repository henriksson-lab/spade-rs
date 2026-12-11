// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::path::{Path, PathBuf};

use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::index::edge_index_builders::GraphPositionFillingIndexBuilder;
use crate::common::assembly_graph::index::edge_position_index::{
    EdgeIdHolder, KmerFreeEdgeIndex, PositionGraph,
};
use crate::common::utils::filesystem::temporary::make_temp_dir;

pub struct EdgeIndexRefiller {
    workdir: PathBuf,
    nthreads: usize,
}

impl EdgeIndexRefiller {
    pub fn new(workdir: &Path) -> Self {
        Self::with_threads(
            workdir,
            std::thread::available_parallelism().map_or(1, usize::from),
        )
    }

    pub fn with_threads(workdir: &Path, nthreads: usize) -> Self {
        Self {
            workdir: workdir.to_owned(),
            nthreads: nthreads.max(1),
        }
    }

    pub fn refill<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
        count: bool,
    ) -> io::Result<()> {
        let builder = GraphPositionFillingIndexBuilder::new(self.nthreads);
        if count {
            builder.build_index_from_graph_counted(
                index,
                graph,
                make_temp_dir(&self.workdir, "edge_index")?,
                0,
            )
        } else {
            builder.build_index_from_graph(index, graph)
        }
    }

    pub fn refill_edges<I: EdgeIdHolder>(
        &self,
        index: &mut KmerFreeEdgeIndex<I>,
        graph: &PositionGraph,
        edges: &[EdgeId],
        count: bool,
    ) -> io::Result<()> {
        let builder = GraphPositionFillingIndexBuilder::new(self.nthreads);
        if count {
            builder.build_index_from_edges_counted(
                index,
                graph,
                edges,
                make_temp_dir(&self.workdir, "edge_index")?,
                0,
            )
        } else {
            builder.build_index_from_edges(index, graph, edges)
        }
    }
}
