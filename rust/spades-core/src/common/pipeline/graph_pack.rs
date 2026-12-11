// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::path::{Path, PathBuf};

use crate::common::alignment::{
    edge_index::EdgeIndex, kmer_mapper::KmerMapper, long_read_storage::LongReadContainer,
    rna::ss_coverage::SsCoverageContainer,
};
use crate::common::assembly_graph::{
    components::connected_component::ConnectedComponentCounter,
    core::{graph::Graph, graph_iterators::SmartEdgeSet, observable_graph::HandlerId},
    graph_support::{detail_coverage::FlankingCoverage, genomic_quality::EdgeQuality},
    handlers::edges_position_handler::EdgesPositionHandler,
    paths::{
        bidirectional_path::TrustedPathsContainer, bidirectional_path_container::PathContainer,
    },
};
use crate::common::paired_info::paired_info::{PairedInfoIndices, UnclusteredPairedInfoIndices};
use crate::common::sequence::genome_storage::GenomeStorage;

use super::genomic_info::GenomicInfo;

#[derive(Clone, Copy)]
pub struct GraphPackOptions {
    pub library_count: usize,
    pub flanking_range: usize,
    pub max_mapping_gap: usize,
    pub max_gap_diff: usize,
    pub nthreads: usize,
}

/// Graph and shared indices for one k-mer iteration.
pub struct GraphPack {
    k: u32,
    workdir: PathBuf,
    options: GraphPackOptions,
    pub graph: Graph,
    pub edge_index: EdgeIndex,
    pub kmer_mapper: KmerMapper,
    pub flanking_coverage: FlankingCoverage,
    pub genomic_info: GenomicInfo,
    pub genome: GenomeStorage,
    pub edge_quality: EdgeQuality,
    pub edge_positions: EdgesPositionHandler,
    pub long_reads: LongReadContainer,
    pub ss_coverage: SsCoverageContainer,
    pub trusted_paths: TrustedPathsContainer,
    pub unclustered_indices: UnclusteredPairedInfoIndices,
    pub clustered_indices: PairedInfoIndices,
    pub scaffolding_indices: PairedInfoIndices,
    pub exspander_paths: PathContainer,
    pub connected_component_counter: ConnectedComponentCounter,
    pub restricted_edges: Option<SmartEdgeSet>,
    edge_index_handler: HandlerId,
    kmer_mapper_handler: HandlerId,
    flanking_coverage_handler: HandlerId,
    edge_quality_handler: HandlerId,
    edge_positions_handler: HandlerId,
}

impl GraphPack {
    pub fn new(
        k: u32,
        workdir: &Path,
        genome: &[impl AsRef<[u8]>],
        options: GraphPackOptions,
        detach_indices: bool,
    ) -> Self {
        let mut graph = Graph::new(k);
        let edge_index = EdgeIndex::with_threads(workdir, options.nthreads);
        let edge_index_handler = edge_index.attach(&mut graph);
        let kmer_mapper = KmerMapper::new(&graph);
        let kmer_mapper_handler = kmer_mapper.attach(&mut graph);
        let flanking_coverage = FlankingCoverage::new(options.flanking_range);
        let flanking_coverage_handler = flanking_coverage.attach(&mut graph);
        let edge_quality = EdgeQuality::new(k);
        let edge_quality_handler = edge_quality.attach(&mut graph);
        let edge_positions =
            EdgesPositionHandler::new(options.max_mapping_gap + k as usize, options.max_gap_diff);
        let edge_positions_handler = edge_positions.attach(&mut graph);
        let connected_component_counter = ConnectedComponentCounter::new();
        connected_component_counter.attach(&mut graph);

        let mut pack = Self {
            k,
            workdir: workdir.to_path_buf(),
            options,
            graph,
            edge_index,
            kmer_mapper,
            flanking_coverage,
            genomic_info: GenomicInfo::default(),
            genome: GenomeStorage::from_chromosome_sequences(genome),
            edge_quality,
            edge_positions,
            long_reads: LongReadContainer::new(options.library_count),
            ss_coverage: SsCoverageContainer::new(options.library_count),
            trusted_paths: vec![Vec::new(); options.library_count],
            unclustered_indices: UnclusteredPairedInfoIndices::new(options.library_count),
            clustered_indices: PairedInfoIndices::new(options.library_count),
            scaffolding_indices: PairedInfoIndices::new(options.library_count),
            exspander_paths: PathContainer::new(),
            connected_component_counter,
            restricted_edges: None,
            edge_index_handler,
            kmer_mapper_handler,
            flanking_coverage_handler,
            edge_quality_handler,
            edge_positions_handler,
        };
        if detach_indices {
            pack.detach_all();
        }
        pack
    }

    pub fn k(&self) -> u32 {
        self.k
    }

    pub fn workdir(&self) -> &Path {
        &self.workdir
    }

    pub fn options(&self) -> GraphPackOptions {
        self.options
    }

    pub fn edge_index_handler(&self) -> HandlerId {
        self.edge_index_handler
    }

    pub fn kmer_mapper_handler(&self) -> HandlerId {
        self.kmer_mapper_handler
    }

    pub fn flanking_coverage_handler(&self) -> HandlerId {
        self.flanking_coverage_handler
    }

    pub fn edge_quality_handler(&self) -> HandlerId {
        self.edge_quality_handler
    }

    pub fn edge_positions_handler(&self) -> HandlerId {
        self.edge_positions_handler
    }

    pub fn is_attached(&self, id: HandlerId) -> bool {
        self.graph
            .action_handler(id)
            .is_some_and(|handler| handler.is_attached())
    }

    pub fn set_attached(&mut self, id: HandlerId, attached: bool) {
        let handler = self
            .graph
            .action_handler_mut(id)
            .expect("graph pack handler");
        match (handler.is_attached(), attached) {
            (true, false) => handler.detach(),
            (false, true) => handler.attach(),
            _ => {}
        }
    }

    pub fn detach_all(&mut self) {
        self.set_attached(self.edge_index_handler, false);
        self.set_attached(self.kmer_mapper_handler, false);
        self.set_attached(self.edge_positions_handler, false);
        self.set_attached(self.edge_quality_handler, false);
    }
}
