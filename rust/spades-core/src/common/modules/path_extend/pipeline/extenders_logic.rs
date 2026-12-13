// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{io, sync::Arc};

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::configs::launch_info::{Dataset, PipelineType};
use crate::common::configs::pe_config_struct::{ScaffoldingMode, is_old_pe_enabled};
use crate::common::library::library_fwd::LibraryType;
use crate::common::math::xmath::round;
use crate::common::pipeline::graph_pack::GraphPack;

use super::super::extension_chooser::{
    CoordinatedCoverageExtensionChooser, IdealBasedExtensionChooser, JointExtensionChooser,
    LongEdgeExtensionChooser, LongReadsExtensionChooser, LongReadsRnaExtensionChooser,
    RnaExtensionChooser, ScaffoldingExtensionChooser, SharedExtensionChooser,
    SimpleCoverageExtensionChooser, SimpleExtensionChooser, TrustedContigsExtensionChooser,
};
use super::super::gap_analyzer::{
    CompositeGapAnalyzer, HammingGapAnalyzer, LaGapAnalyzer, SharedGapAnalyzer,
};
use super::super::paired_library::{PairedLibrary, make_new_lib};
use super::super::path_extender::{
    LoopResolutionOptions, MultiExtender, PathExtender, RnaScaffoldingPathExtender,
    ScaffoldingPathExtender, SimpleExtender,
};
use super::super::pe_utils::GraphCoverageMap;
use super::super::scaff_supplementary::{
    ScaffoldingUniqueEdgeStorage, UniqueData, UsedUniqueStorage,
};
use super::super::scaffolder2015::connection_condition2015::{
    LongReadsLibConnectionCondition, PairedLibConnectionCondition,
};
use super::super::scaffolder2015::extension_chooser2015::ExtensionChooser2015;
use super::super::weight_counter::{
    CoverageAwareIdealInfoProvider, GlobalCoverageAwareIdealInfoProvider, PathCoverWeightCounter,
    ReadCountWeightCounter, SharedIdealInfoProvider,
};
use super::launch_support::{PathExtendParamsContainer, PeLaunchSupport};

pub type Extender<'a> = Box<dyn PathExtender + 'a>;
pub type Extenders<'a> = Vec<Extender<'a>>;
pub type ExtenderTriplets<'a> = Vec<ExtenderTriplet<'a>>;

pub struct ExtenderTriplet<'a> {
    pub lib_type: LibraryType,
    pub lib_index: usize,
    pub extender: Extender<'a>,
}

impl<'a> ExtenderTriplet<'a> {
    pub fn new(lib_type: LibraryType, lib_index: usize, extender: Extender<'a>) -> Self {
        Self {
            lib_type,
            lib_index,
            extender,
        }
    }

    pub fn get_priority(library: LibraryType) -> i32 {
        match library {
            LibraryType::SangerReads => -13,
            LibraryType::PacBioReads => -12,
            LibraryType::NanoporeReads => -11,
            LibraryType::TrustedContigs => -10,
            LibraryType::SingleReads => -9,
            LibraryType::PairedEnd => -8,
            LibraryType::HqMatePairs => -7,
            LibraryType::MatePairs => -6,
            LibraryType::TslReads => -5,
            LibraryType::PathExtendContigs => -4,
            LibraryType::UntrustedContigs => -3,
            LibraryType::FlRnaReads => -2,
            LibraryType::AssemblyGraph => -1,
            LibraryType::Clouds10x | LibraryType::TellSeqReads => {
                panic!("library type has no path extension priority")
            }
        }
    }

    fn key(&self) -> (i32, usize) {
        (Self::get_priority(self.lib_type), self.lib_index)
    }
}

pub fn extract_extenders(triplets: ExtenderTriplets<'_>) -> Extenders<'_> {
    triplets
        .into_iter()
        .map(|triplet| triplet.extender)
        .collect()
}

pub struct ExtendersGenerator<'a> {
    dataset: &'a Dataset,
    params: &'a PathExtendParamsContainer<'a>,
    pack: &'a GraphPack,
    graph: &'a Graph,
    coverage: &'a Arc<GraphCoverageMap>,
    unique_data: &'a UniqueData,
    used: &'a UsedUniqueStorage<'a>,
    support: &'a PeLaunchSupport<'a, 'a>,
    plasmid_decomposition: bool,
}

impl<'a> ExtendersGenerator<'a> {
    pub fn new(
        dataset: &'a Dataset,
        params: &'a PathExtendParamsContainer<'a>,
        pack: &'a GraphPack,
        coverage: &'a Arc<GraphCoverageMap>,
        unique_data: &'a UniqueData,
        used: &'a UsedUniqueStorage<'a>,
        support: &'a PeLaunchSupport<'a, 'a>,
    ) -> Self {
        Self {
            dataset,
            params,
            pack,
            graph: &pack.graph,
            coverage,
            unique_data,
            used,
            support,
            plasmid_decomposition: matches!(
                params.mode,
                PipelineType::Plasmid | PipelineType::Metaextrachromosomal
            ),
        }
    }

    pub fn with_plasmid_decomposition(mut self, enabled: bool) -> Self {
        self.plasmid_decomposition = enabled;
        self
    }

    fn loop_options(
        &self,
        insert_size: usize,
        investigate_short_loops: bool,
        use_short_loop_cov_resolver: bool,
    ) -> LoopResolutionOptions {
        LoopResolutionOptions {
            insert_size,
            investigate_short_loops,
            use_short_loop_cov_resolver,
            plasmid: self.plasmid_decomposition,
        }
    }

    fn make_long_reads_extension_chooser(
        &self,
        library_index: usize,
        coverage: Arc<GraphCoverageMap>,
    ) -> SharedExtensionChooser<'a> {
        let kind = self.dataset.reads[library_index].library_type();
        let config = self.support.get_long_reads_config(kind);
        let max_repeat_length = self.params.pset.extension_options.max_repeat_length;
        if kind == LibraryType::TrustedContigs {
            Arc::new(TrustedContigsExtensionChooser::new(
                self.graph,
                coverage,
                config.filtering,
                config.weight_priority,
                config.unique_edge_priority,
                config.min_significant_overlap,
                max_repeat_length,
                self.params.uneven_depth,
                false,
            ))
        } else {
            Arc::new(LongReadsExtensionChooser::new(
                self.graph,
                coverage,
                config.filtering,
                config.weight_priority,
                config.unique_edge_priority,
                config.min_significant_overlap,
                max_repeat_length,
                self.params.uneven_depth,
            ))
        }
    }

    fn make_long_reads_extender(
        &self,
        library_index: usize,
        coverage: Arc<GraphCoverageMap>,
    ) -> Extender<'a> {
        let library = &self.dataset.reads[library_index];
        let repeat_length = if library.is_contig_lib() {
            10_000
        } else {
            10_000.max(library.data().unmerged_read_length)
        };
        let use_coverage = self
            .support
            .use_coverage_resolver_for_single_reads(library.library_type());
        let investigate = library.is_contig_lib() || library.is_long_read_lib() || use_coverage;
        Box::new(SimpleExtender::new(
            self.pack,
            self.coverage,
            self.used,
            self.make_long_reads_extension_chooser(library_index, coverage),
            self.loop_options(repeat_length, investigate, use_coverage),
            0.0,
        ))
    }

    fn make_long_edge_pe_extender(
        &self,
        library_index: usize,
        investigate_loops: bool,
    ) -> Extender<'a> {
        let lib = &self.dataset.reads[library_index];
        let paired = make_new_lib(self.graph, lib, &self.pack.clustered_indices[library_index]);
        let config = self.params.pset;
        let weight = Arc::new(PathCoverWeightCounter::new(
            self.graph,
            paired.clone(),
            config.normalize_weight,
            config.extension_options.single_threshold,
            None,
        ));
        let opts = self.support.get_extension_opts(paired.as_ref(), config);
        let chooser = Arc::new(LongEdgeExtensionChooser::new(
            self.graph,
            weight,
            opts.weight_threshold,
            opts.priority_coeff,
        ));
        Box::new(SimpleExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.loop_options(paired.get_is_max(), investigate_loops, false),
            opts.weight_threshold,
        ))
    }

    fn make_gap_analyzer(&self, variation: f64) -> SharedGapAnalyzer<'a> {
        let opts = &self.params.pset.scaffolder_options;
        let mut joiners: Vec<SharedGapAnalyzer<'a>> = Vec::new();
        if opts.use_la_gap_joiner {
            joiners.push(Arc::new(LaGapAnalyzer::new(
                self.graph,
                opts.min_overlap_length,
                opts.flank_multiplication_coefficient,
                opts.flank_addition_coefficient,
            )));
        }
        let basic_overlap =
            (opts.basic_overlap_coeff as i32 as usize).wrapping_mul(self.dataset.read_length);
        joiners.push(Arc::new(HammingGapAnalyzer::new(
            self.graph,
            opts.min_gap_score,
            opts.short_overlap as usize,
            basic_overlap,
        )));
        Arc::new(CompositeGapAnalyzer::new(
            self.graph,
            joiners,
            round(opts.max_can_overlap * variation) as usize,
            round(-opts.var_coeff * variation) as i32,
            opts.artificial_gap,
        ))
    }

    fn make_scaffolding_extender(&self, library_index: usize) -> Extender<'a> {
        let lib = &self.dataset.reads[library_index];
        let paired = make_new_lib(
            self.graph,
            lib,
            &self.pack.scaffolding_indices[library_index],
        );
        let opts = &self.params.pset.scaffolder_options;
        let weight = Arc::new(ReadCountWeightCounter::new(
            self.graph,
            paired.clone(),
            true,
            None,
        ));
        let chooser = Arc::new(ScaffoldingExtensionChooser::new(
            self.graph,
            weight,
            opts.cl_threshold,
            opts.var_coeff,
            0.0,
        ));
        Box::new(ScaffoldingPathExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.make_gap_analyzer(paired.get_is_var()),
            paired.get_is_max(),
            false,
            self.params.avoid_rc_connections,
            true,
        ))
    }

    fn make_rna_scaffolding_extender(&self, library_index: usize) -> io::Result<Extender<'a>> {
        let lib = &self.dataset.reads[library_index];
        let paired = make_new_lib(
            self.graph,
            lib,
            &self.pack.unclustered_indices[library_index],
        );
        let opts = &self.params.pset.scaffolder_options;
        let counter = Arc::new(ReadCountWeightCounter::new(
            self.graph,
            paired.clone(),
            true,
            None,
        ));
        let chooser = Arc::new(ScaffoldingExtensionChooser::new(
            self.graph,
            counter.clone(),
            f64::from(opts.cutoff),
            opts.var_coeff,
            opts.rel_cov_cutoff,
        ));
        let strict_chooser = Arc::new(ScaffoldingExtensionChooser::new(
            self.graph,
            counter,
            f64::from(opts.hard_cutoff),
            opts.var_coeff,
            opts.rel_cov_cutoff,
        ));
        let min_overlap = opts.min_overlap_for_rna_scaffolding.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "RNA scaffolding requires a minimum overlap",
            )
        })?;
        Ok(Box::new(RnaScaffoldingPathExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            strict_chooser,
            self.make_gap_analyzer(paired.get_is_var()),
            paired.get_is_max(),
            false,
            min_overlap,
        )))
    }

    fn make_long_reads_rna_extension_chooser(
        &self,
        library_index: usize,
        coverage: Arc<GraphCoverageMap>,
    ) -> SharedExtensionChooser<'a> {
        let config = self
            .support
            .get_long_reads_config(self.dataset.reads[library_index].library_type());
        Arc::new(LongReadsRnaExtensionChooser::new(
            self.graph,
            coverage,
            config.filtering,
            config.min_significant_overlap,
        ))
    }

    fn make_long_reads_rna_extender(
        &self,
        library_index: usize,
        coverage: Arc<GraphCoverageMap>,
    ) -> Extender<'a> {
        let library = &self.dataset.reads[library_index];
        let repeat_length = if library.is_contig_lib() {
            10_000
        } else {
            10_000.max(library.data().unmerged_read_length)
        };
        Box::new(MultiExtender::new(
            self.pack,
            self.coverage,
            self.used,
            self.make_long_reads_rna_extension_chooser(library_index, coverage),
            self.loop_options(repeat_length, false, false),
            0.0,
        ))
    }

    fn make_mate_pair_scaffolding_extender(
        &self,
        library_index: usize,
        storage: &'a ScaffoldingUniqueEdgeStorage,
    ) -> io::Result<Extender<'a>> {
        let lib = &self.dataset.reads[library_index];
        let raw = &self.pack.unclustered_indices[library_index];
        let clustered = &self.pack.clustered_indices[library_index];
        let paired: PairedLibrary<'a> = if raw.size() > clustered.size() {
            make_new_lib(self.graph, lib, raw)
        } else if clustered.size() != 0 {
            make_new_lib(self.graph, lib, clustered)
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("library {library_index} has no paired information for scaffolding"),
            ));
        };

        let pset = self.params.pset;
        let condition = Arc::new(PairedLibConnectionCondition::new(
            self.graph,
            paired.clone(),
            library_index,
            0,
        ));
        let chooser = Arc::new(ExtensionChooser2015::new(
            self.graph,
            None,
            condition,
            storage,
            pset.scaffolder_options.cl_threshold,
            pset.scaffolder_options.var_coeff,
            pset.scaffolding2015.relative_weight_cutoff,
            self.graph.size() <= pset.scaffolding2015.graph_connectivity_max_edges,
        ));
        Ok(Box::new(ScaffoldingPathExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.make_gap_analyzer(paired.get_is_var()),
            paired.get_is_max(),
            false,
            self.params.avoid_rc_connections,
            false,
        )))
    }

    fn make_coord_coverage_extender(&self, library_index: usize) -> Extender<'a> {
        let lib = &self.dataset.reads[library_index];
        let paired = make_new_lib(self.graph, lib, &self.pack.clustered_indices[library_index]);
        let pset = self.params.pset;
        let opts = pset.extension_options;
        let provider = Arc::new(CoverageAwareIdealInfoProvider::new(
            self.graph,
            paired.clone(),
            lib.data().unmerged_read_length,
        ));
        let weight = Arc::new(PathCoverWeightCounter::new(
            self.graph,
            paired,
            pset.normalize_weight,
            opts.single_threshold,
            Some(provider.clone()),
        ));
        let paired_chooser = Arc::new(IdealBasedExtensionChooser::new(
            self.graph,
            weight,
            opts.weight_threshold,
            opts.priority_coeff,
        ));
        let coverage_chooser = Arc::new(CoordinatedCoverageExtensionChooser::new(
            self.graph,
            provider,
            pset.coordinated_coverage.max_edge_length_in_repeat,
            pset.coordinated_coverage.delta,
            pset.coordinated_coverage.min_path_len,
        ));
        let chooser = Arc::new(JointExtensionChooser::new(
            self.graph,
            paired_chooser,
            coverage_chooser,
        ));
        Box::new(SimpleExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.loop_options(usize::MAX, false, false),
            opts.weight_threshold,
        ))
    }

    fn make_rna_extender(&self, library_index: usize, investigate_loops: bool) -> Extender<'a> {
        let lib = &self.dataset.reads[library_index];
        let paired = make_new_lib(self.graph, lib, &self.pack.clustered_indices[library_index]);
        let pset = self.params.pset;
        let provider = Arc::new(CoverageAwareIdealInfoProvider::new(
            self.graph,
            paired.clone(),
            lib.data().unmerged_read_length,
        ));
        let weight = Arc::new(PathCoverWeightCounter::new(
            self.graph,
            paired.clone(),
            pset.normalize_weight,
            pset.extension_options.single_threshold,
            Some(provider),
        ));
        let opts = self.support.get_extension_opts(paired.as_ref(), pset);
        let chooser = Arc::new(RnaExtensionChooser::new(
            self.graph,
            weight,
            opts.weight_threshold,
            opts.priority_coeff,
        ));
        Box::new(MultiExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.loop_options(paired.get_is_max(), investigate_loops, false),
            opts.weight_threshold,
        ))
    }

    fn make_simple_coverage_extender(&self, library_index: usize) -> Extender<'a> {
        let options = self.params.pset.simple_coverage_resolver;
        let chooser = Arc::new(SimpleCoverageExtensionChooser::new(
            &self.pack.ss_coverage[library_index],
            self.graph,
            options.coverage_margin,
            options.max_coverage_variation,
            options.min_upper_coverage,
        ));
        Box::new(SimpleExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.loop_options(1000, false, false),
            0.0,
        ))
    }

    fn make_pe_extender(&self, library_index: usize, investigate_loops: bool) -> Extender<'a> {
        let lib = &self.dataset.reads[library_index];
        let paired = make_new_lib(self.graph, lib, &self.pack.clustered_indices[library_index]);
        assert!(
            !paired.is_mp(),
            "tried to create paired-end extender for mate-pair library"
        );
        let pset = self.params.pset;
        let opts = pset.extension_options;
        let read_length = lib.data().unmerged_read_length;
        let provider: SharedIdealInfoProvider<'a> =
            if self.params.uneven_depth || self.params.mode == PipelineType::Moleculo {
                Arc::new(CoverageAwareIdealInfoProvider::new(
                    self.graph,
                    paired.clone(),
                    read_length,
                ))
            } else {
                let coverage = self.support.estimate_lib_coverage(library_index);
                Arc::new(GlobalCoverageAwareIdealInfoProvider::new(
                    self.graph,
                    paired.clone(),
                    read_length,
                    coverage,
                ))
            };
        let weight = Arc::new(PathCoverWeightCounter::new(
            self.graph,
            paired.clone(),
            pset.normalize_weight,
            opts.single_threshold,
            Some(provider),
        ));
        let chooser = Arc::new(SimpleExtensionChooser::new(
            self.graph,
            weight,
            opts.weight_threshold,
            opts.priority_coeff,
        ));
        Box::new(SimpleExtender::new(
            self.pack,
            self.coverage,
            self.used,
            chooser,
            self.loop_options(paired.get_is_max(), investigate_loops, false),
            opts.weight_threshold,
        ))
    }

    pub fn make_pe_extenders(&self) -> Extenders<'a> {
        self.dataset
            .reads
            .libraries()
            .iter()
            .enumerate()
            .filter(|(_, lib)| self.support.is_for_pe_extender(lib))
            .map(|(index, _)| self.make_pe_extender(index, false))
            .collect()
    }

    pub fn make_mp_extenders(&self) -> io::Result<Extenders<'a>> {
        let mut result = self.make_mp_extenders_using(&self.unique_data.main_unique_storage)?;
        for storage in &self.unique_data.unique_storages {
            result.extend(self.make_mp_extenders_using(storage)?);
        }
        Ok(result)
    }

    fn make_mp_extenders_using(
        &self,
        storage: &'a ScaffoldingUniqueEdgeStorage,
    ) -> io::Result<Extenders<'a>> {
        let mut result = Vec::new();
        for (index, lib) in self.dataset.reads.libraries().iter().enumerate() {
            if lib.is_mate_pair() {
                result.push(ExtenderTriplet::new(
                    lib.library_type(),
                    index,
                    self.make_mate_pair_scaffolding_extender(index, storage)?,
                ));
            }
        }
        result.sort_by_key(ExtenderTriplet::key);
        Ok(extract_extenders(result))
    }

    pub fn make_pb_scaffolding_extenders(&self) -> Extenders<'a> {
        let mut result = Vec::new();
        let pset = self.params.pset;
        for (index, lib) in self.dataset.reads.libraries().iter().enumerate() {
            if self.support.is_for_single_read_scaffolder(lib) {
                let condition = Arc::new(LongReadsLibConnectionCondition::new(
                    self.graph,
                    index,
                    2,
                    self.unique_data.long_reads_cov_map[index].clone(),
                ));
                let chooser = Arc::new(ExtensionChooser2015::new(
                    self.graph,
                    None,
                    condition,
                    &self.unique_data.unique_pb_storage,
                    pset.scaffolder_options.cl_threshold,
                    pset.scaffolder_options.var_coeff,
                    pset.scaffolding2015.relative_weight_cutoff,
                    true,
                ));
                result.push(ExtenderTriplet::new(
                    lib.library_type(),
                    index,
                    Box::new(ScaffoldingPathExtender::new(
                        self.pack,
                        self.coverage,
                        self.used,
                        chooser,
                        self.make_gap_analyzer(1000.0),
                        10_000,
                        false,
                        self.params.avoid_rc_connections,
                        false,
                    )),
                ));
            }
        }
        result.sort_by_key(ExtenderTriplet::key);
        extract_extenders(result)
    }

    pub fn make_coverage_extenders(&self) -> Extenders<'a> {
        vec![self.make_coord_coverage_extender(0)]
    }

    fn print_extenders(&self, names: impl IntoIterator<Item = (&'static str, &'static str)>) {
        if !self.params.debug_extenders {
            return;
        }
        eprintln!("Extenders in vector:");
        for (extender, chooser) in names {
            // Match the native GNU RTTI names for the path_extend namespace.
            eprintln!("Extender #iN11path_extend{}{extender}E", extender.len());
            eprintln!("    Extender #iN11path_extend{}{chooser}E", chooser.len());
        }
    }

    pub fn make_basic_extenders(&self) -> io::Result<Extenders<'a>> {
        let mut basic = Vec::new();
        let mut loop_resolving = Vec::new();
        let mut scaffolding = Vec::new();
        let pset = self.params.pset;
        let plasmid_mode = matches!(
            self.params.mode,
            PipelineType::Plasmid | PipelineType::Metaextrachromosomal
        );

        for (index, lib) in self.dataset.reads.libraries().iter().enumerate() {
            let kind = lib.library_type();
            let triplet = |extender, extender_name, chooser_name| {
                (
                    ExtenderTriplet::new(kind, index, extender),
                    (extender_name, chooser_name),
                )
            };
            let pe_triplet = |investigate_loops| {
                triplet(
                    self.make_pe_extender(index, investigate_loops),
                    "SimpleExtender",
                    "SimpleExtensionChooser",
                )
            };
            let mate_pair_triplet = || {
                self.make_mate_pair_scaffolding_extender(
                    index,
                    &self.unique_data.main_unique_storage,
                )
                .map(|extender| {
                    triplet(extender, "ScaffoldingPathExtender", "ExtensionChooser2015")
                })
            };
            if self.support.is_for_single_read_extender(lib)
                && !self.plasmid_decomposition
                && !plasmid_mode
            {
                let coverage = self.unique_data.long_reads_cov_map[index].clone();
                let entry = if pset.multi_path_extend {
                    triplet(
                        self.make_long_reads_rna_extender(index, coverage),
                        "MultiExtender",
                        "LongReadsRNAExtensionChooser",
                    )
                } else {
                    let chooser_name = if kind == LibraryType::TrustedContigs {
                        "TrustedContigsExtensionChooser"
                    } else {
                        "LongReadsExtensionChooser"
                    };
                    triplet(
                        self.make_long_reads_extender(index, coverage),
                        "SimpleExtender",
                        chooser_name,
                    )
                };
                basic.push(entry);
            }

            if self.support.is_for_pe_extender(lib) {
                if is_old_pe_enabled(pset.sm) {
                    if self.params.mode == PipelineType::Moleculo {
                        basic.push(triplet(
                            self.make_long_edge_pe_extender(index, false),
                            "SimpleExtender",
                            "LongEdgeExtensionChooser",
                        ));
                    } else {
                        basic.push(pe_triplet(false));
                        if pset.multi_path_extend {
                            if pset.simple_coverage_resolver.enabled {
                                basic.push(triplet(
                                    self.make_simple_coverage_extender(index),
                                    "SimpleExtender",
                                    "SimpleCoverageExtensionChooser",
                                ));
                            }
                            basic.push(triplet(
                                self.make_rna_extender(index, false),
                                "MultiExtender",
                                "RNAExtensionChooser",
                            ));
                        }
                    }
                } else if pset.sm == ScaffoldingMode::V2015 {
                    basic.push(mate_pair_triplet()?);
                }
            }

            if self.support.is_for_short_loop_extender(lib) && is_old_pe_enabled(pset.sm) {
                loop_resolving.push(pe_triplet(true));
            }

            if self.support.is_for_scaffolding_extender(lib)
                && self.params.use_scaffolder
                && pset.scaffolder_options.enabled
            {
                if self.params.mode == PipelineType::Rna {
                    scaffolding.push(triplet(
                        self.make_rna_scaffolding_extender(index)?,
                        "RNAScaffoldingPathExtender",
                        "ScaffoldingExtensionChooser",
                    ));
                } else {
                    scaffolding.push(triplet(
                        self.make_scaffolding_extender(index),
                        "ScaffoldingPathExtender",
                        "ScaffoldingExtensionChooser",
                    ));
                    if pset.sm == ScaffoldingMode::Combined {
                        scaffolding.push(mate_pair_triplet()?);
                    }
                }
            }
        }

        basic.sort_by_key(|(triplet, _)| triplet.key());
        scaffolding.sort_by_key(|(triplet, _)| triplet.key());
        loop_resolving.sort_by_key(|(triplet, _)| triplet.key());
        basic.extend(scaffolding);
        basic.extend(loop_resolving);
        self.print_extenders(basic.iter().map(|(_, names)| *names));
        Ok(basic
            .into_iter()
            .map(|(triplet, _)| triplet.extender)
            .collect())
    }
}
