// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path, sync::Arc};

use crate::common::{
    adt::{cqf::Cqf, cyclic_hash::SymmetricCyclicHash},
    assembly_graph::{
        construction::{
            debruijn_graph_constructor::DeBruijnGraphExtensionConstructor,
            early_simplification::{EarlyLowComplexityClipperProcessor, EarlyTipClipperProcessor},
        },
        graph_support::coverage_filling::fill_conjugate_coverage_and_flanking_from_phm,
    },
    configs::{config_common::InfoTree, launch_info::PipelineType},
    io::{
        dataset_support::read_converter::{
            SequencingLibraryT, single_binary_readers, single_binary_readers_for_libs,
        },
        reads::{
            coverage_filtering_read_wrapper::{CoverageFilter, cov_filtering_wrap_list},
            io_helper::BinarySingleStreams,
            multifile_reader::{
                multifile_wrap_pair, scoped_multifile_wrap, scoped_multifile_wrap_pair,
            },
            read_stream_vector::ReadStreamList,
            single_read::SingleReadSeq,
        },
    },
    kmer_index::{
        extension_index::{
            kmer_extension_index::DeBruijnExtensionIndex,
            kmer_extension_index_builder::{DeBruijnExtensionIndexBuilder, count_kpomers},
        },
        kmer_counting::{estimate_cardinality_upper_bound, fill_coverage_histogram},
        kmer_mph::boophf::Boophf,
        ph_map::{
            coverage_hash_map_builder::{CoverageHashMapBuilder, CoverageMap},
            storing_traits::{DefaultStoring, StoringTypeFilter},
        },
    },
    library::{
        library::DataSet,
        library_data::LibraryData,
        library_fwd::{LibraryOrientation, LibraryType},
    },
    modules::graph_construction::KmerFiles,
    pipeline::{
        graph_pack::GraphPack,
        graph_pack_helpers::detach_edge_index,
        stage::{AssemblyStage, CompositeStage, StagePhase},
    },
    utils::filesystem::temporary::{TmpDir, make_temp_dir},
};

use super::read_conversion::ReadConversionContext;

pub trait ConstructionContext: ReadConversionContext {
    fn graph_pack(&self) -> &GraphPack;
    fn graph_pack_mut(&mut self) -> &mut GraphPack;

    fn take_additional_contigs(&mut self) -> Option<BinarySingleStreams> {
        None
    }

    fn print_detail(
        &mut self,
        _: crate::common::assembly_graph::stats::picture_dump::InfoPrinterPos,
    ) -> io::Result<()> {
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub struct ConstructionConfig {
    pub keep_perfect_loops: bool,
    pub read_buffer_size: usize,
    pub read_cov_threshold: u32,
    pub early_tip_clipper: bool,
    pub early_tip_length_bound: Option<usize>,
    pub gap_closer_enable: bool,
}

impl ConstructionConfig {
    pub fn load(base: &InfoTree) -> io::Result<Self> {
        Ok(Self {
            keep_perfect_loops: base.get("construction.keep_perfect_loops")?,
            read_buffer_size: buffer_size(base.get("construction.read_buffer_size")?)?,
            read_cov_threshold: base.get("construction.read_cov_threshold")?,
            early_tip_clipper: base.get("construction.early_tip_clipper.enable")?,
            early_tip_length_bound: base
                .get_optional("construction.early_tip_clipper.length_bound")?,
            gap_closer_enable: base.get("gap_closer_enable")?,
        })
    }

    pub fn apply_overlay(&mut self, overlay: &InfoTree) -> io::Result<()> {
        if let Some(value) = overlay.get_optional("construction.keep_perfect_loops")? {
            self.keep_perfect_loops = value;
        }
        if let Some(value) = overlay.get_optional("construction.read_buffer_size")? {
            self.read_buffer_size = buffer_size(value)?;
        }
        if let Some(value) = overlay.get_optional("construction.read_cov_threshold")? {
            self.read_cov_threshold = value;
        }
        if let Some(value) = overlay.get_optional("construction.early_tip_clipper.enable")? {
            self.early_tip_clipper = value;
        }
        if let Some(value) = overlay.get_optional("construction.early_tip_clipper.length_bound")? {
            self.early_tip_length_bound = Some(value);
        }
        if let Some(value) = overlay.get_optional("gap_closer_enable")? {
            self.gap_closer_enable = value;
        }
        Ok(())
    }
}

fn buffer_size(mebibytes: usize) -> io::Result<usize> {
    mebibytes
        .checked_mul(1024 * 1024)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "read buffer size overflow"))
}

pub fn construction<C: ConstructionContext + 'static>(
    params: ConstructionConfig,
    mode: PipelineType,
) -> impl AssemblyStage<C> {
    let mut stage = CompositeStage::new(
        "de Bruijn graph construction",
        "construction",
        move |context: &mut C, _| ConstructionStorage::init(context, params),
        |_, _| Ok(()),
    );
    if params.read_cov_threshold != 0 {
        stage.add(ConstructionPhase::CoverageFilter);
    }
    stage.add(ConstructionPhase::KmerCounting);
    stage.add(ConstructionPhase::ExtensionIndexBuilder);
    if matches!(mode, PipelineType::Rna | PipelineType::Rnaviral) {
        stage.add(ConstructionPhase::EarlyAtClipper);
    }
    if params.early_tip_clipper && !params.gap_closer_enable {
        stage.add(ConstructionPhase::EarlyTipClipper);
    }
    stage.add(ConstructionPhase::GraphCondenser);
    stage.add(ConstructionPhase::PhmCoverageFiller);
    stage
}

pub(crate) struct ConstructionStorage {
    pub(crate) k: usize,
    pub(crate) params: ConstructionConfig,
    pub(crate) workdir: TmpDir,
    pub(crate) read_streams: BinarySingleStreams,
    pub(crate) contigs_streams: BinarySingleStreams,
    pub(crate) kmers: Option<KmerFiles>,
    pub(crate) extension: Option<DeBruijnExtensionIndex<Boophf>>,
}

impl ConstructionStorage {
    fn init(
        context: &mut impl ConstructionContext,
        params: ConstructionConfig,
    ) -> io::Result<Self> {
        Self::init_with_stream_count(context, params, 0)
    }

    pub(crate) fn init_with_stream_count(
        context: &mut impl ConstructionContext,
        params: ConstructionConfig,
        stream_count: usize,
    ) -> io::Result<Self> {
        let pack = context.graph_pack();
        let workdir = make_temp_dir(pack.workdir(), "construction")?;
        let k = pack.k() as usize;
        let additional = context.take_additional_contigs();
        let launch = context.launch_info_mut();
        let dataset = &mut launch.dataset;
        let mut trusted = add_trusted_contigs(&dataset.reads)?;
        if launch.use_additional_contigs {
            let streams = match additional {
                Some(streams) => streams,
                None => additional_contig_streams(&launch.additional_contigs, launch.max_threads)?,
            };
            trusted = merge_read_streams(trusted, streams);
        }

        let libraries: Vec<_> = dataset
            .reads
            .libraries()
            .iter()
            .enumerate()
            .filter_map(|(i, lib)| lib.is_graph_constructable().then_some(i))
            .collect();
        let read_streams =
            single_binary_readers_for_libs(&dataset.reads, &libraries, true, true, stream_count)?;
        let mut unmerged_length = dataset.unmerged_read_length;
        let mut merged_length = 0;
        let mut total_nucls = 0;
        let mut read_count = 0;
        for i in libraries {
            let data = dataset.reads.libraries()[i].data();
            if data.unmerged_read_length == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "failed to determine unmerged read length for library #{}",
                        data.lib_index
                    ),
                ));
            }
            unmerged_length = unmerged_length.max(data.unmerged_read_length);
            merged_length = merged_length.max(data.merged_read_length);
            total_nucls += data.total_nucls;
            read_count += data.read_count;
        }
        dataset.unmerged_read_length = unmerged_length;
        dataset.read_length = unmerged_length.max(merged_length);
        dataset.average_read_length = total_nucls as f64 / read_count as f64;

        Ok(Self {
            k,
            params,
            workdir,
            read_streams,
            contigs_streams: trusted,
            kmers: None,
            extension: None,
        })
    }
}

fn add_trusted_contigs(libraries: &DataSet<LibraryData>) -> io::Result<BinarySingleStreams> {
    let indices: Vec<_> = libraries
        .libraries()
        .iter()
        .enumerate()
        .filter_map(|(i, lib)| (lib.library_type() == LibraryType::TrustedContigs).then_some(i))
        .collect();
    if indices.is_empty() {
        return Ok(BinarySingleStreams::default());
    }
    single_binary_readers_for_libs(libraries, &indices, true, false, 0)
}

fn additional_contig_streams(path: &Path, max_threads: usize) -> io::Result<BinarySingleStreams> {
    let mut lib = SequencingLibraryT::default();
    lib.set_type(LibraryType::TrustedContigs);
    lib.set_orientation(LibraryOrientation::Undefined);
    let data = lib.data_mut();
    data.lib_index = usize::MAX;
    let bin = &mut data.binary_reads_info;
    bin.single_read_prefix = path
        .join("contigs")
        .into_os_string()
        .into_string()
        .map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "contig cache prefix is not valid UTF-8",
            )
        })?;
    bin.bin_reads_info_file = path.join("contigs_info");
    bin.binary_converted = true;
    bin.chunk_num = max_threads;
    single_binary_readers(&lib, true, false, 0)
}

fn merge_read_streams(
    first: BinarySingleStreams,
    second: BinarySingleStreams,
) -> BinarySingleStreams {
    let count = first.size().max(second.size());
    let mut first = first.into_iter();
    let mut second = second.into_iter();
    let mut streams = BinarySingleStreams::default();
    for _ in 0..count {
        streams.push_back(match (first.next(), second.next()) {
            (Some(a), Some(b)) => multifile_wrap_pair(a, b),
            (Some(stream), None) | (None, Some(stream)) => stream,
            (None, None) => unreachable!(),
        });
    }
    streams
}

pub(crate) fn temp_merge_read_streams<'a>(
    first: &'a mut BinarySingleStreams,
    second: &'a mut BinarySingleStreams,
) -> ReadStreamList<'a, SingleReadSeq> {
    let count = first.size().max(second.size());
    let mut first = first.iter_mut();
    let mut second = second.iter_mut();
    let mut streams = ReadStreamList::default();
    for _ in 0..count {
        streams.push_back(match (first.next(), second.next()) {
            (Some(a), Some(b)) => scoped_multifile_wrap_pair(a, b),
            (Some(stream), None) | (None, Some(stream)) => scoped_multifile_wrap(stream),
            (None, None) => unreachable!(),
        });
    }
    streams
}

pub(crate) enum ConstructionPhase {
    CoverageFilter,
    KmerCounting,
    ExtensionIndexBuilder,
    EarlyAtClipper,
    EarlyTipClipper,
    GraphCondenser,
    PhmCoverageFiller,
}

impl<C: ConstructionContext> StagePhase<C, ConstructionStorage> for ConstructionPhase {
    fn name(&self) -> &str {
        match self {
            Self::CoverageFilter => "k-mer multiplicity estimation",
            Self::KmerCounting => "k+1-mer counting",
            Self::ExtensionIndexBuilder => "Extension index construction",
            Self::EarlyAtClipper => "Early A/T remover",
            Self::EarlyTipClipper => "Early tip clipping",
            Self::GraphCondenser => "Condensing graph",
            Self::PhmCoverageFiller => "Filling coverage indices (PHM)",
        }
    }

    fn id(&self) -> &str {
        match self {
            Self::CoverageFilter => "cqf_filter",
            Self::KmerCounting => "kpomer_counting",
            Self::ExtensionIndexBuilder => "extension_index_construction",
            Self::EarlyAtClipper => "early_at_remover",
            Self::EarlyTipClipper => "early_tip_clipper",
            Self::GraphCondenser => "graph_condensing",
            Self::PhmCoverageFiller => "coverage_filling_phm",
        }
    }

    fn run(
        &mut self,
        context: &mut C,
        storage: &mut ConstructionStorage,
        _: Option<&str>,
    ) -> io::Result<()> {
        let nthreads = storage.read_streams.size();
        match self {
            Self::CoverageFilter => {
                if nthreads == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "no input streams specified",
                    ));
                }
                let k = storage.k + 1;
                let threshold = storage.params.read_cov_threshold;
                let hasher: SymmetricCyclicHash = SymmetricCyclicHash::new(k as u32);
                let filter = StoringTypeFilter::<DefaultStoring>::default();
                let count = estimate_cardinality_upper_bound(
                    k,
                    &mut storage.read_streams,
                    &hasher,
                    &filter,
                )?;
                let cqf = Arc::new(Cqf::new(((count as f64 * 1.2) as u64).saturating_add(1))?);
                fill_coverage_histogram(
                    &cqf,
                    k,
                    &hasher,
                    &mut storage.read_streams,
                    threshold.into(),
                    &filter,
                )?;
                storage.read_streams = cov_filtering_wrap_list(
                    std::mem::take(&mut storage.read_streams),
                    CoverageFilter::new(k, hasher, cqf, threshold),
                )?;
            }
            Self::KmerCounting => {
                if nthreads == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "no input streams specified",
                    ));
                }
                let mut streams = temp_merge_read_streams(
                    &mut storage.read_streams,
                    &mut storage.contigs_streams,
                );
                storage.kmers = Some(count_kpomers(
                    storage.workdir.clone(),
                    storage.k,
                    &mut streams,
                    storage.params.read_buffer_size,
                )?);
            }
            Self::ExtensionIndexBuilder => {
                storage.extension = Some(
                    DeBruijnExtensionIndexBuilder.build_extension_index_from_kpomers(
                        storage.workdir.clone(),
                        storage.k,
                        storage.kmers.as_ref().expect("k-mer counting phase"),
                        nthreads,
                        storage.params.read_buffer_size,
                    )?,
                );
            }
            Self::EarlyAtClipper => {
                let index = storage.extension.as_ref().expect("extension index phase");
                let clipper = EarlyLowComplexityClipperProcessor::new(index, 0.8, 10, 200);
                clipper.remove_at_edges(nthreads)?;
                clipper.remove_at_tips(nthreads)?;
            }
            Self::EarlyTipClipper => {
                let bound = storage.params.early_tip_length_bound.unwrap_or_else(|| {
                    context
                        .launch_info()
                        .dataset
                        .read_length
                        .wrapping_sub(storage.k)
                });
                let index = storage.extension.as_ref().expect("extension index phase");
                EarlyTipClipperProcessor::new(index, bound).clip_tips(nthreads)?;
            }
            Self::GraphCondenser => {
                let pack = context.graph_pack_mut();
                detach_edge_index(pack);
                let index = storage.extension.as_ref().expect("extension index phase");
                DeBruijnGraphExtensionConstructor::new(&mut pack.graph, index)
                    .construct_graph_parallel(storage.params.keep_perfect_loops, nthreads)?;
                storage.extension = None;
            }
            Self::PhmCoverageFiller => {
                let kmers = storage.kmers.as_ref().expect("k-mer counting phase");
                let mut coverage = CoverageMap::new(kmers.k());
                CoverageHashMapBuilder.build_index(
                    &mut coverage,
                    kmers,
                    &mut storage.read_streams,
                )?;

                let pack = context.graph_pack_mut();
                fill_conjugate_coverage_and_flanking_from_phm(
                    &coverage,
                    &mut pack.graph,
                    &pack.flanking_coverage,
                    nthreads,
                );
                let mut histogram = Vec::new();
                for count in coverage
                    .values()
                    .iter()
                    .copied()
                    .filter(|count| *count != 0)
                {
                    let count = count as usize;
                    if histogram.len() < count {
                        histogram.resize(count, 0);
                    }
                    histogram[count - 1] += 2;
                }
                pack.genomic_info.set_cov_histogram(histogram);
            }
        }
        Ok(())
    }
}
