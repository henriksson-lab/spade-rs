// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::path::{Path, PathBuf};

use crate::common::assembly_graph::paths::bidirectional_path_io::io_support::{
    ContigNameGenerator, DefaultContigNameGenerator, PlasmidContigNameGenerator,
    TranscriptNameGenerator,
};
use crate::common::configs::{
    launch_info::{Dataset, PipelineType},
    pe_config_struct::{ExtensionOptionsT, LongReads, MainPeParamsT, ParamSetT, ScaffoldingMode},
};
use crate::common::library::{
    library::{SequencingLibrary, SequencingLibraryBase},
    library_data::LibraryData,
    library_fwd::LibraryType,
};
use crate::common::pipeline::graph_pack::GraphPack;

use super::super::paired_library::PairedInfoLibrary;

type Library = SequencingLibrary<LibraryData>;

pub fn find_max_is_right_quantile(dataset: &Dataset, include_mate_pairs: bool) -> usize {
    dataset
        .reads
        .libraries()
        .iter()
        .filter(|lib| lib.is_paired() && (include_mate_pairs || !lib.is_mate_pair()))
        .map(|lib| lib.data().insert_size_right_quantile as usize)
        .max()
        .unwrap_or(0)
}

pub fn has_long_reads(dataset: &Dataset) -> bool {
    dataset
        .reads
        .libraries()
        .iter()
        .any(|lib| lib.is_long_read_lib() || lib.is_contig_lib())
}

pub fn make_contig_name_generator(
    mode: PipelineType,
    pack: &GraphPack,
) -> Box<dyn ContigNameGenerator + '_> {
    match mode {
        PipelineType::Plasmid => Box::new(PlasmidContigNameGenerator::new(
            &pack.connected_component_counter,
        )),
        PipelineType::Rna => Box::new(TranscriptNameGenerator::default()),
        _ => Box::new(DefaultContigNameGenerator),
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct StrandSpecificity {
    pub ss_enabled: bool,
    pub antisense: bool,
}

pub struct PathExtendParamsContainer<'a> {
    pub pe_cfg: &'a MainPeParamsT,
    pub pset: &'a ParamSetT,
    pub ss: &'a StrandSpecificity,
    pub output_dir: PathBuf,
    pub etc_dir: PathBuf,
    pub mode: PipelineType,
    pub uneven_depth: bool,
    pub avoid_rc_connections: bool,
    pub use_scaffolder: bool,
    pub debug_extenders: bool,
    pub stage_diagnostics: bool,
    pub traverse_loops: bool,
    pub min_edge_len: usize,
    pub max_path_diff: usize,
    pub max_polisher_gap: usize,
}

impl<'a> PathExtendParamsContainer<'a> {
    pub fn new(
        dataset: &Dataset,
        pe_cfg: &'a MainPeParamsT,
        strand_specificity: &'a StrandSpecificity,
        output_dir: &Path,
        mode: PipelineType,
        uneven_depth: bool,
        avoid_rc_connections: bool,
        use_scaffolder: bool,
    ) -> Self {
        let pset = &pe_cfg.param_set;
        let traverse_loops =
            use_scaffolder && pset.scaffolder_options.enabled && mode != PipelineType::Rna;
        let paired_quantile = find_max_is_right_quantile(dataset, true);
        let max_polisher_gap = if has_long_reads(dataset) {
            paired_quantile.max(10_000)
        } else {
            paired_quantile
        };
        let max_path_diff = if mode == PipelineType::Rna || mode.is_metagenomic_pipeline() {
            0
        } else {
            paired_quantile
        };
        Self {
            pe_cfg,
            pset,
            ss: strand_specificity,
            output_dir: output_dir.to_owned(),
            etc_dir: output_dir.join(&pe_cfg.etc_dir),
            mode,
            uneven_depth,
            avoid_rc_connections,
            use_scaffolder,
            debug_extenders: false,
            stage_diagnostics: false,
            traverse_loops,
            min_edge_len: 0,
            max_path_diff,
            max_polisher_gap,
        }
    }
}

/// The repeat-resolution stage delegates extension and scaffolding to a launcher.
pub trait PathExtendLaunch {
    fn launch(
        &mut self,
        dataset: &Dataset,
        params: &PathExtendParamsContainer<'_>,
        pack: &mut GraphPack,
    ) -> io::Result<()>;
}

pub struct PeLaunchSupport<'p, 'a> {
    dataset: &'a Dataset,
    params: &'p PathExtendParamsContainer<'a>,
}

impl<'p, 'a> PeLaunchSupport<'p, 'a> {
    pub fn new(dataset: &'a Dataset, params: &'p PathExtendParamsContainer<'a>) -> Self {
        Self { dataset, params }
    }

    pub fn get_extension_opts<'s>(
        &self,
        library: &dyn PairedInfoLibrary,
        pset: &'s ParamSetT,
    ) -> &'s ExtensionOptionsT {
        if library.is_mp() {
            &pset.mate_pair_options
        } else {
            &pset.extension_options
        }
    }

    pub fn has_only_mp_libs(&self) -> bool {
        self.dataset
            .reads
            .libraries()
            .iter()
            .all(|lib| lib.is_mate_pair() && lib.data().mean_insert_size > 0.0)
    }

    pub fn has_only_single_reads(&self) -> bool {
        self.dataset.reads.libraries().iter().all(|lib| {
            lib.library_type() == LibraryType::SingleReads && lib.data().single_reads_mapped
        })
    }

    pub fn is_for_single_read_extender(&self, lib: &Library) -> bool {
        lib.data().single_reads_mapped || lib.is_long_read_lib() || lib.is_contig_lib()
    }

    pub fn is_for_single_read_scaffolder(&self, lib: &Library) -> bool {
        lib.is_long_read_lib()
            || (lib.is_contig_lib() && lib.library_type() != LibraryType::PathExtendContigs)
    }

    pub fn is_for_pe_extender(&self, lib: &Library) -> bool {
        lib.library_type() == LibraryType::PairedEnd && lib.data().mean_insert_size > 0.0
    }

    pub fn is_for_short_loop_extender(&self, lib: &Library) -> bool {
        self.is_for_pe_extender(lib)
    }

    pub fn is_for_scaffolding_extender(&self, lib: &Library) -> bool {
        self.is_for_pe_extender(lib)
    }

    pub fn use_coverage_resolver_for_single_reads(&self, kind: LibraryType) -> bool {
        (self.has_only_mp_libs() && kind == LibraryType::HqMatePairs)
            || self.has_only_single_reads()
    }

    pub fn lib_str(&self, count: usize) -> &'static str {
        if count == 1 { "library" } else { "libraries" }
    }

    pub fn get_long_reads_config(&self, kind: LibraryType) -> &LongReads {
        let long_reads = &self.params.pe_cfg.long_reads;
        let long = SequencingLibraryBase::is_long_read_type(kind);
        let contig = SequencingLibraryBase::is_contig_type(kind);
        if self.params.pset.multi_path_extend && (long || contig) {
            &long_reads.rna_long_reads
        } else if long {
            &long_reads.pacbio_reads
        } else if kind == LibraryType::PathExtendContigs {
            &long_reads.meta_contigs
        } else if contig {
            &long_reads.contigs
        } else {
            &long_reads.single_reads
        }
    }

    pub fn find_max_mpis(&self) -> usize {
        self.dataset
            .reads
            .libraries()
            .iter()
            .filter(|lib| lib.is_mate_pair())
            .map(|lib| lib.data().mean_insert_size as usize)
            .max()
            .unwrap_or(0)
    }

    pub fn has_long_reads(&self) -> bool {
        has_long_reads(self.dataset)
    }

    pub fn has_long_reads_scaffolding(&self) -> bool {
        self.dataset
            .reads
            .libraries()
            .iter()
            .any(|lib| self.is_for_single_read_scaffolder(lib))
    }

    pub fn has_mp_reads(&self) -> bool {
        self.dataset
            .reads
            .libraries()
            .iter()
            .any(|library| library.is_mate_pair())
    }

    pub fn single_reads_mapped(&self) -> bool {
        self.dataset
            .reads
            .libraries()
            .iter()
            .any(|lib| lib.data().single_reads_mapped)
    }

    pub fn estimate_lib_coverage(&self, lib_index: usize) -> f64 {
        let fraction = self.dataset.reads.libraries()[lib_index].data().total_nucls as f64
            / self.total_nucls_in_graph() as f64;
        fraction * self.dataset.average_coverage
    }

    pub fn total_nucls_in_graph(&self) -> u64 {
        self.dataset
            .reads
            .libraries()
            .iter()
            .filter(|lib| lib.is_graph_constructable())
            .map(|lib| lib.data().total_nucls)
            .sum()
    }

    pub fn needs_unique_edge_storage(&self) -> bool {
        let mode = self.params.pset.sm;
        !(mode == ScaffoldingMode::Old
            || (mode == ScaffoldingMode::OldPe2015
                && !self.has_long_reads_scaffolding()
                && !self.has_mp_reads()))
    }
}
