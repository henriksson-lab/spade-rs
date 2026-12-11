// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::assembly_graph::{
    construction::{
        debruijn_graph_constructor::DeBruijnGraphExtensionConstructor,
        early_simplification::EarlyTipClipperProcessor,
    },
    core::graph::Graph,
    graph_support::{
        coverage_filling::fill_coverage_and_flanking_from_phm, detail_coverage::FlankingCoverage,
    },
};
use crate::common::io::reads::read_stream_vector::ReadStreamList;
use crate::common::kmer_index::{
    extension_index::{
        kmer_extension_index::DeBruijnExtensionIndex,
        kmer_extension_index_builder::DeBruijnExtensionIndexBuilder,
    },
    kmer_mph::{
        kmer_index::MphfBackend, kmer_index_builder::KmerDiskStorage, kmer_splitters::SplitterRead,
    },
    ph_map::coverage_hash_map_builder::{CoverageHashMapBuilder, CoverageMap},
};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::utils::filesystem::temporary::TmpDir;

pub type KmerFiles = KmerDiskStorage<RtSeq>;

pub struct ConstructionParams {
    pub read_buffer_size: usize,
    pub early_tip_length_bound: Option<usize>,
    pub keep_perfect_loops: bool,
}

/// The graph constructor uses the mapping index only after condensation.
pub trait ConstructionEdgeIndex {
    fn is_attached(&self) -> bool;
    fn refill(&mut self, graph: &Graph) -> io::Result<()>;
    fn attach(&mut self, graph: &mut Graph);
}

pub fn early_clip_tips<M: MphfBackend + Sync>(
    params: &ConstructionParams,
    extension: &DeBruijnExtensionIndex<M>,
    nthreads: usize,
) -> io::Result<()> {
    if let Some(length_bound) = params.early_tip_length_bound {
        EarlyTipClipperProcessor::new(extension, length_bound).clip_tips(nthreads)?;
    }
    Ok(())
}

pub fn construct_graph_using_extension_index<R: SplitterRead>(
    params: &ConstructionParams,
    workdir: TmpDir,
    streams: &mut ReadStreamList<'_, R>,
    graph: &mut Graph,
) -> io::Result<KmerFiles> {
    let nthreads = streams.size();
    if nthreads == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no input streams specified",
        ));
    }
    let (extension, kmers) = DeBruijnExtensionIndexBuilder.build_extension_index_from_stream(
        workdir,
        graph.k() as usize,
        streams,
        params.read_buffer_size,
    )?;
    early_clip_tips(params, &extension, nthreads)?;
    DeBruijnGraphExtensionConstructor::new(graph, &extension)
        .construct_graph_parallel(params.keep_perfect_loops, nthreads)?;
    Ok(kmers)
}

pub fn construct_graph<R: SplitterRead>(
    params: &ConstructionParams,
    workdir: TmpDir,
    streams: &mut ReadStreamList<'_, R>,
    graph: &mut Graph,
) -> io::Result<KmerFiles> {
    construct_graph_using_extension_index(params, workdir, streams, graph)
}

pub fn construct_graph_with_index<R: SplitterRead>(
    params: &ConstructionParams,
    workdir: TmpDir,
    streams: &mut ReadStreamList<'_, R>,
    graph: &mut Graph,
    index: &mut impl ConstructionEdgeIndex,
) -> io::Result<KmerFiles> {
    if index.is_attached() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "graph index must be detached while constructing the graph",
        ));
    }
    let kmers = construct_graph(params, workdir, streams, graph)?;
    index.refill(graph)?;
    index.attach(graph);
    Ok(kmers)
}

pub fn construct_graph_with_coverage<R: SplitterRead>(
    params: &ConstructionParams,
    workdir: TmpDir,
    streams: &mut ReadStreamList<'_, R>,
    graph: &mut Graph,
    index: &mut impl ConstructionEdgeIndex,
    flanking_coverage: &FlankingCoverage,
) -> io::Result<()> {
    let kmers = construct_graph_with_index(params, workdir, streams, graph, index)?;
    let mut coverage = CoverageMap::new(graph.k() + 1);
    CoverageHashMapBuilder.build_index(&mut coverage, &kmers, streams)?;
    fill_coverage_and_flanking_from_phm(&coverage, graph, flanking_coverage, streams.size());
    Ok(())
}
