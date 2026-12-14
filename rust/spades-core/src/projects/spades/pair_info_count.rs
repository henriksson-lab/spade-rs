// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::{
    alignment::{
        bwa_index::{AlignmentMode, GraphAligner, RetainAlignments},
        bwa_sequence_mapper::BwaReadMapper,
        edge_index::EdgeIndex,
        kmer_mapper::KmerMapper,
        sequence_mapper::BasicSequenceMapper,
        sequence_mapper_fwd::SequenceMapper,
        sequence_mapper_notifier::{
            MapLibBase, MapLibFunc, SequenceMapperListener, prepare_mapping,
        },
    },
    assembly_graph::core::{basic_graph_stats::nx, graph::Graph},
    configs::{
        config_common::{InfoTree, load, load_child},
        launch_info::PipelineType,
    },
    io::dataset_support::read_converter::SequencingLibraryT,
    library::{library::DataSet, library_data::LibraryData, library_fwd::LibraryType},
    paired_info::paired_info_utils::{
        PairedMappingCache, collect_lib_information_with_cache, fill_edge_pair_filter_with_cache,
        fill_paired_index_with_cache,
    },
    pipeline::{
        graph_pack::GraphPack,
        graph_pack_helpers::{detach_edge_index, ensure_basic_mapping, init_rr_indices},
        stage::{AssemblyStage, SavesPolicy},
    },
};

#[derive(Clone, Copy, Default)]
enum SingleReadResolvingMode {
    All,
    #[default]
    OnlySingleLibs,
    None,
}

const fn parse_single_read_mode(value: &str) -> Option<SingleReadResolvingMode> {
    match value.as_bytes() {
        b"all" => Some(SingleReadResolvingMode::All),
        b"only_single_libs" => Some(SingleReadResolvingMode::OnlySingleLibs),
        b"none" => Some(SingleReadResolvingMode::None),
        _ => None,
    }
}

#[derive(Clone, Default)]
pub struct PairInfoCountConfig {
    min_edge_length: usize,
    single_reads_rr: SingleReadResolvingMode,
    calculate_coverage_for_each_lib: bool,
    strand_specific: bool,
    raw_filter_threshold: u32,
    rounding_threshold: f64,
    rounding_coeff: f64,
    max_distance_coeff: f64,
    trusted_aligner: TrustedAlignerConfig,
}

impl PairInfoCountConfig {
    pub fn from_info(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut config = Self::default();
        for (index, tree) in std::iter::once(base).chain(overlays.iter()).enumerate() {
            let complete = index == 0;
            load(
                &mut config.min_edge_length,
                tree,
                "min_edge_length_for_is_count",
                complete,
            )?;
            load(
                &mut config.calculate_coverage_for_each_lib,
                tree,
                "calculate_coverage_for_each_lib",
                complete,
            )?;
            if complete || tree.contains_direct("single_reads_rr") {
                let mode: String = tree.get("single_reads_rr")?;
                config.single_reads_rr = parse_single_read_mode(&mode).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid single_reads_rr mode {mode:?}"),
                    )
                })?;
            }
            load_child(
                &mut config.strand_specific,
                tree,
                "strand_specificity",
                complete,
                |enabled, node, complete| load(enabled, node, "ss_enabled", complete),
            )?;
            load_child(
                &mut config,
                tree,
                "de",
                complete,
                |config, node, complete| {
                    load(
                        &mut config.raw_filter_threshold,
                        node,
                        "raw_filter_threshold",
                        complete,
                    )?;
                    load(
                        &mut config.rounding_threshold,
                        node,
                        "rounding_threshold",
                        complete,
                    )?;
                    load(&mut config.rounding_coeff, node, "rounding_coeff", complete)?;
                    load(
                        &mut config.max_distance_coeff,
                        node,
                        "max_distance_coeff",
                        complete,
                    )
                },
            )?;
        }
        config.trusted_aligner = TrustedAlignerConfig::load(base, overlays)?;
        Ok(config)
    }
}

fn choose_proper_mapper<'a>(
    graph: &'a Graph,
    index: &'a EdgeIndex,
    substitutions: &'a KmerMapper,
    library: &SequencingLibraryT,
    graph_aligner: GraphAligner,
) -> io::Result<Box<dyn SequenceMapper + 'a>> {
    let kind = library.library_type();
    if kind == LibraryType::MatePairs
        || (kind == LibraryType::PairedEnd
            && library.data().unmerged_read_length < graph.k() as usize)
    {
        return Ok(Box::new(BwaReadMapper::with_aligner(
            graph,
            AlignmentMode::Default,
            RetainAlignments::Default,
            graph_aligner,
        )?));
    }
    Ok(Box::new(BasicSequenceMapper::new(
        graph,
        index,
        substitutions,
        true,
    )))
}

fn has_good_rr_libs(dataset: &DataSet<LibraryData>) -> bool {
    dataset.libraries().iter().any(|lib| {
        !lib.is_contig_lib()
            && (!lib.is_paired() || lib.data().mean_insert_size != 0.0)
            && lib.is_repeat_resolvable()
    })
}

fn has_only_mp(dataset: &DataSet<LibraryData>) -> bool {
    dataset.libraries().iter().all(|lib| {
        matches!(
            lib.library_type(),
            LibraryType::PathExtendContigs | LibraryType::MatePairs | LibraryType::HqMatePairs
        )
    })
}

fn should_obtain_single_reads_paths(
    config: &PairInfoCountConfig,
    mode: PipelineType,
    dataset: &DataSet<LibraryData>,
    index: usize,
) -> bool {
    match config.single_reads_rr {
        SingleReadResolvingMode::All => true,
        SingleReadResolvingMode::OnlySingleLibs => {
            (!has_good_rr_libs(dataset)
                || has_only_mp(dataset)
                || dataset[index].library_type() == LibraryType::SingleReads)
                && (!mode.is_metagenomic_pipeline() || mode == PipelineType::Rnaviral)
        }
        SingleReadResolvingMode::None => false,
    }
}

pub struct PairInfoCount {
    config: PairInfoCountConfig,
    preliminary: bool,
}

impl PairInfoCount {
    pub fn new(preliminary: bool, config: PairInfoCountConfig) -> Self {
        Self {
            config,
            preliminary,
        }
    }

    fn count_library(
        &self,
        pack: &mut GraphPack,
        reads: &mut SequencingLibraryT,
        map_lib: &dyn MapLibBase,
        index: usize,
        edge_length_threshold: usize,
        readers: usize,
        local_replay: bool,
        graph_aligner: GraphAligner,
    ) -> io::Result<bool> {
        let mapper = prepare_mapping(
            map_lib,
            choose_proper_mapper(
                &pack.graph,
                &pack.edge_index,
                &pack.kmer_mapper,
                reads,
                graph_aligner,
            ),
        )?;
        let data = reads.data();
        let cache = if local_replay && data.binary_reads_info.chunk_num == 1 {
            PairedMappingCache::for_read_count(data.read_count)
        } else {
            None
        };
        let mut edgepairs = 0;
        if !collect_lib_information_with_cache(
            &pack.graph,
            map_lib,
            mapper.as_ref(),
            &mut edgepairs,
            reads,
            edge_length_threshold,
            readers,
            cache.as_ref(),
        )? {
            reads.data_mut().mean_insert_size = 0.0;
            return Ok(false);
        }

        let cache = cache.and_then(PairedMappingCache::finish);
        let config = &self.config;
        let filter =
            if config.raw_filter_threshold > 0 && reads.library_type() == LibraryType::PairedEnd {
                Some(fill_edge_pair_filter_with_cache(
                    &pack.graph,
                    mapper.as_ref(),
                    reads,
                    edgepairs,
                    map_lib,
                    readers,
                    cache.as_ref(),
                )?)
            } else {
                None
            };
        if reads.data().mean_insert_size != 0.0 {
            let rounding = if filter.is_some() {
                (config.max_distance_coeff
                    * reads.data().insert_size_deviation
                    * config.rounding_coeff)
                    .min(config.rounding_threshold) as u32
            } else {
                0
            };
            fill_paired_index_with_cache(
                &pack.graph,
                map_lib,
                mapper.as_ref(),
                reads,
                &mut pack.unclustered_indices[index],
                filter,
                config.raw_filter_threshold,
                rounding,
                true,
                readers,
                cache.as_ref(),
            )?;
        }
        Ok(true)
    }
}

use crate::common::{
    alignment::{
        long_read_mapper::{LongReadMapper, TrustedAlignerConfig},
        rna::ss_coverage_filler::SsCoverageFiller,
    },
    io::{
        dataset_support::{
            dataset_readers::single_easy_readers, read_converter::single_binary_readers,
        },
        reads::file_read_flags::FileReadFlags,
    },
    pipeline::assembly_context::AssemblyContext,
};

impl PairInfoCount {
    fn process_single_reads(
        &self,
        pack: &mut GraphPack,
        reads: &mut SequencingLibraryT,
        map_lib: &dyn MapLibBase,
        index: usize,
        readers: usize,
        use_binary: bool,
        map_paired: bool,
        obtain_paths: bool,
        graph_aligner: GraphAligner,
    ) -> io::Result<usize> {
        let kind = reads.library_type();
        let mapper = prepare_mapping(
            map_lib,
            choose_proper_mapper(
                &pack.graph,
                &pack.edge_index,
                &pack.kmer_mapper,
                reads,
                graph_aligner,
            ),
        )?;
        let paths = &mut pack.long_reads[index];
        let trusted = &mut pack.trusted_paths[index];
        let long_reader = LongReadMapper::with_config(
            &pack.graph,
            paths,
            trusted,
            kind,
            self.config.trusted_aligner,
        );
        let mut listeners: Vec<&dyn SequenceMapperListener> = Vec::new();
        if obtain_paths || reads.is_contig_lib() {
            listeners.push(&long_reader);
            reads.data_mut().single_reads_mapped = true;
        }

        let coverage_filler = SsCoverageFiller::new(
            &pack.graph,
            &mut pack.ss_coverage[index],
            !self.config.strand_specific,
        );
        let calculate_coverage = self.config.calculate_coverage_for_each_lib;
        if calculate_coverage {
            listeners.push(&coverage_filler);
        }
        let map_paired = map_paired || calculate_coverage;
        if use_binary {
            let mut streams = prepare_mapping(
                map_lib,
                single_binary_readers(reads, false, map_paired, readers),
            )?;
            map_lib.map_single_seq(&listeners, mapper.as_ref(), &mut streams)?;
        } else {
            let mut streams = prepare_mapping(
                map_lib,
                single_easy_readers(reads, false, map_paired, false, FileReadFlags::default()),
            )?;
            map_lib.map_single(&listeners, mapper.as_ref(), &mut streams)?;
        }
        drop(long_reader);
        Ok(paths.size())
    }

    fn execute_libraries(
        &self,
        context: &mut AssemblyContext,
        map_lib: &dyn MapLibBase,
        readers: usize,
        local_replay: bool,
    ) -> io::Result<()> {
        let mode = context.launch.mode;
        let graph_aligner = context.launch.graph_aligner;
        let mut length_threshold = self.config.min_edge_length;
        if !mode.is_metagenomic_pipeline() {
            length_threshold = length_threshold.max(nx(&context.pack.graph, 50.0));
        }

        let pack = &mut context.pack;
        let dataset = &mut context.launch.dataset.reads;
        for index in 0..dataset.lib_count() {
            let lib = &dataset[index];
            if lib.is_hybrid_lib() {
                continue;
            }
            if lib.is_contig_lib() {
                let obtain_paths =
                    should_obtain_single_reads_paths(&self.config, mode, dataset, index);
                self.process_single_reads(
                    pack,
                    &mut dataset[index],
                    map_lib,
                    index,
                    readers,
                    false,
                    false,
                    obtain_paths,
                    graph_aligner,
                )?;
                continue;
            }
            if lib.is_paired()
                && !self.count_library(
                    pack,
                    &mut dataset[index],
                    map_lib,
                    index,
                    length_threshold,
                    readers,
                    local_replay,
                    graph_aligner,
                )?
            {
                continue;
            }
            let obtain_paths = should_obtain_single_reads_paths(&self.config, mode, dataset, index);
            if obtain_paths || self.config.calculate_coverage_for_each_lib {
                context.launch.use_single_reads |= obtain_paths;
                self.process_single_reads(
                    pack,
                    &mut dataset[index],
                    map_lib,
                    index,
                    readers,
                    true,
                    true,
                    obtain_paths,
                    graph_aligner,
                )?;
            }
        }
        Ok(())
    }

    pub fn execute(
        &self,
        context: &mut AssemblyContext,
        map_lib: &dyn MapLibBase,
        readers: usize,
    ) -> io::Result<()> {
        self.execute_impl(context, map_lib, readers, false)
    }

    fn execute_impl(
        &self,
        context: &mut AssemblyContext,
        map_lib: &dyn MapLibBase,
        readers: usize,
        local_replay: bool,
    ) -> io::Result<()> {
        init_rr_indices(&mut context.pack);
        prepare_mapping(
            map_lib,
            ensure_basic_mapping(&mut context.pack, !context.launch.frugal),
        )?;
        let result = self.execute_libraries(context, map_lib, readers, local_replay);
        detach_edge_index(&mut context.pack);
        result
    }
}

impl AssemblyStage<AssemblyContext> for PairInfoCount {
    fn name(&self) -> &str {
        if self.preliminary {
            "Preliminary Paired Information Counting"
        } else {
            "Paired Information Counting"
        }
    }

    fn id(&self) -> &str {
        if self.preliminary {
            "late_pair_info_count_preliminary"
        } else {
            "late_pair_info_count"
        }
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        self.execute_impl(context, &MapLibFunc, 0, true)
    }
}
