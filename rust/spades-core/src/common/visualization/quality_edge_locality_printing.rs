// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use crate::common::assembly_graph::{
    core::graph::EdgeId,
    graph_support::genomic_quality::{EdgeQuality, QualityLoggingRemovalHandler},
    index::edge_position_index::PositionGraph,
};

use super::{
    graph_colorer::GraphColorer, graph_labeler::GraphLabeler,
    visualization_utils::LocalityPrintingRh,
};

pub struct QualityEdgeLocalityPrintingRh<'a> {
    quality: QualityLoggingRemovalHandler<'a>,
    printing: LocalityPrintingRh<'a>,
}

impl<'a> QualityEdgeLocalityPrintingRh<'a> {
    pub fn new(
        quality: &'a EdgeQuality,
        labeler: &'a dyn GraphLabeler,
        colorer: &'a dyn GraphColorer,
        output_folder: &'a Path,
        handle_all: bool,
    ) -> Self {
        Self {
            quality: QualityLoggingRemovalHandler::new(quality, handle_all),
            printing: LocalityPrintingRh::new(labeler, colorer, output_folder),
        }
    }

    pub fn handle_delete(&mut self, graph: &PositionGraph, edge: EdgeId) -> io::Result<()> {
        let before = self.quality.positive_removed();
        self.quality.handle_delete(graph, edge);
        if self.quality.positive_removed() != before {
            self.handle_positive_quality(graph, edge)?;
        }
        Ok(())
    }

    pub fn handle_positive_quality(&self, graph: &PositionGraph, edge: EdgeId) -> io::Result<()> {
        let quality = self.quality.quality_handler().quality(graph, edge);
        self.printing
            .handle_delete(graph, edge, &format!("_{quality:.6}"))
    }

    pub fn statistics(&self) -> &QualityLoggingRemovalHandler<'a> {
        &self.quality
    }
}
