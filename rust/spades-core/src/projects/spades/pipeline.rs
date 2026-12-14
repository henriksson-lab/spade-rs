// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

pub mod spades;
pub mod spades_pipeline;

use std::{cell::RefCell, io, rc::Rc};

use crate::common::{
    configs::config_common::InfoTree,
    modules::chromosome_remover::PlasmidConfig,
    pipeline::{
        assembly_context::AssemblyContext,
        stage::{AssemblyStage, StageManager},
    },
    stages::{
        construction::{ConstructionConfig, construction},
        genomic_info_filler::GenomicInfoFiller,
        read_conversion::ReadConversion,
        simplification::{RawSimplification, Simplification, SimplificationCleanup},
        ss_edge_split::SsEdgeSplit,
    },
    utils::perf::serial_time_trace::SerialTimeTrace,
};

use super::gap_closer::{GapClosing, GapClosingConfig};
use super::load_graph::LoadGraph;
use super::{
    chromosome_removal::ChromosomeRemoval,
    distance_estimation::{DistanceEstimation, DistanceEstimationConfig},
    domain_graph_construction::DomainGraphConstruction,
    extract_domains::{ExtractDomains, HmmMatchingConfig},
    hybrid_aligning::HybridLibrariesAligning,
    mismatch_correction::MismatchCorrection,
    pair_info_count::{PairInfoCount, PairInfoCountConfig},
    repeat_resolving::{RepeatResolution, RepeatResolutionConfig},
    restricted_edges_filling::RestrictedEdgesFilling,
    second_phase_setup::SecondPhaseSetup,
    series_analysis::SeriesAnalysis,
    wastewater_disentangle::WastewaterDisentangle,
};

pub(crate) trait AssemblyStageFactory {
    fn construction(
        &self,
        params: ConstructionConfig,
        mode: PipelineType,
    ) -> impl AssemblyStage<AssemblyContext> + 'static;

    fn gap_closing(
        &self,
        id: &'static str,
        config: GapClosingConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static;

    fn mismatch_correction(&self) -> impl AssemblyStage<AssemblyContext> + 'static;

    fn pair_info_count(
        &self,
        preliminary: bool,
        config: PairInfoCountConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static;

    fn distance_estimation(
        &self,
        preliminary: bool,
        config: DistanceEstimationConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static;
}

struct SerialStages;

impl AssemblyStageFactory for SerialStages {
    fn construction(
        &self,
        params: ConstructionConfig,
        mode: PipelineType,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        construction(params, mode)
    }

    fn gap_closing(
        &self,
        id: &'static str,
        config: GapClosingConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        GapClosing::new(id, config)
    }

    fn mismatch_correction(&self) -> impl AssemblyStage<AssemblyContext> + 'static {
        MismatchCorrection
    }

    fn pair_info_count(
        &self,
        preliminary: bool,
        config: PairInfoCountConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        PairInfoCount::new(preliminary, config)
    }

    fn distance_estimation(
        &self,
        preliminary: bool,
        config: DistanceEstimationConfig,
    ) -> impl AssemblyStage<AssemblyContext> + 'static {
        DistanceEstimation::new(preliminary, config)
    }
}

pub fn add_graph_simplification_stages(
    stages: &mut StageManager<AssemblyContext>,
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<()> {
    add_graph_simplification_stages_with(stages, context, base, overlays, &SerialStages)
}

fn add_graph_simplification_stages_with(
    stages: &mut StageManager<AssemblyContext>,
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
    factory: &impl AssemblyStageFactory,
) -> io::Result<()> {
    let gap = GapClosingConfig::load(base, overlays)?;
    let construction = {
        let mut config = ConstructionConfig::load(base)?;
        for overlay in overlays {
            config.apply_overlay(overlay)?;
        }
        config
    };
    if gap.before_raw_simplify && gap.before_simplify {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "early gap closing has two configured positions",
        ));
    }

    let mut preliminary: bool = base.get("two_step_rr")?;
    let mut intermediate_contigs: bool = base.get("use_intermediate_contigs")?;
    let mut correct_mismatches: bool = base.get("correct_mismatches")?;
    let mut sewage = base.get_optional("sewage")?.unwrap_or(false);
    let mut sewage_matrix = base.get_optional("sewage_matrix")?;
    for overlay in overlays {
        if let Some(value) = overlay.get_optional("two_step_rr")? {
            preliminary = value;
        }
        if let Some(value) = overlay.get_optional("use_intermediate_contigs")? {
            intermediate_contigs = value;
        }
        if let Some(value) = overlay.get_optional("correct_mismatches")? {
            correct_mismatches = value;
        }
        if let Some(value) = overlay.get_optional("sewage")? {
            sewage = value;
        }
        if let Some(value) = overlay.get_optional("sewage_matrix")? {
            sewage_matrix = Some(value);
        }
    }
    preliminary &= context.launch.rr_enable;
    let raw = RawSimplification::from_info(base, overlays, preliminary)?;
    let preliminary_simplification = preliminary
        .then(|| Simplification::from_info(base, overlays, true))
        .transpose()?;
    let simplification = Simplification::from_info(base, overlays, false)?;
    let cleanup = SimplificationCleanup::from_info(base, overlays)?;
    let strand_split = SsEdgeSplit::from_info(base, overlays)?;
    let close_gaps = construction.gap_closer_enable;
    if sewage {
        stages.add(RestrictedEdgesFilling::new(true));
    }
    if close_gaps && gap.before_raw_simplify {
        stages.add(factory.gap_closing("early_gapcloser", gap));
    }
    stages.add(raw);
    if close_gaps && gap.before_simplify {
        stages.add(factory.gap_closing("early_gapcloser", gap));
    }
    if let Some(preliminary) = preliminary_simplification {
        stages.add(preliminary);
        if close_gaps && gap.after_simplify {
            stages.add(factory.gap_closing("prelim_gapcloser", gap));
        }
        if intermediate_contigs {
            use crate::common::modules::path_extend::pipeline::launcher::PathExtendLauncher;

            add_paired_library_stages_with(stages, base, overlays, true, factory)?;
            stages.add(RepeatResolution::new(
                true,
                RepeatResolutionConfig::load(base, overlays)?,
                PathExtendLauncher,
            ));
            let hmm = HmmMatchingConfig::load(base, overlays)?;
            if let Some(config) = &hmm {
                stages.add(ExtractDomains::new(config.clone()));
            }
            let output = ContigOutputConfig::load(base, overlays)?;
            let contigs_name = output.contigs_name.clone();
            stages.add(ContigOutput::new(
                get_preliminary_stage_output(&output),
                output,
                "SPAdes",
                PACKAGE_VERSION.trim(),
            ));
            stages.add(SecondPhaseSetup::new(contigs_name));
            if hmm.is_some() {
                stages.add(RestrictedEdgesFilling::new(false));
            }
        }
    }
    stages.add(simplification);
    if close_gaps && gap.after_simplify {
        stages.add(factory.gap_closing("late_gapcloser", gap));
    }
    if sewage {
        let matrix = sewage_matrix.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "missing wastewater lineage matrix",
            )
        })?;
        stages.add(WastewaterDisentangle::new(matrix));
    }
    stages.add(cleanup);
    if correct_mismatches && !context.launch.frugal {
        stages.add(factory.mismatch_correction());
    }
    if strand_split.is_enabled_for(context.launch.main_iteration) {
        stages.add(strand_split);
    }
    Ok(())
}

pub fn add_paired_library_stages(
    stages: &mut StageManager<AssemblyContext>,
    base: &InfoTree,
    overlays: &[InfoTree],
    preliminary: bool,
) -> io::Result<()> {
    add_paired_library_stages_with(stages, base, overlays, preliminary, &SerialStages)
}

fn add_paired_library_stages_with(
    stages: &mut StageManager<AssemblyContext>,
    base: &InfoTree,
    overlays: &[InfoTree],
    preliminary: bool,
    factory: &impl AssemblyStageFactory,
) -> io::Result<()> {
    let counting = PairInfoCountConfig::from_info(base, overlays)?;
    let estimation = DistanceEstimationConfig::from_info(base, overlays)?;
    stages.add(factory.pair_info_count(preliminary, counting));
    stages.add(factory.distance_estimation(preliminary, estimation));
    Ok(())
}

pub fn add_repeat_resolution_stages(
    stages: &mut StageManager<AssemblyContext>,
    base: &InfoTree,
    overlays: &[InfoTree],
    preliminary: bool,
) -> io::Result<()> {
    add_repeat_resolution_stages_with(stages, base, overlays, preliminary, &SerialStages)
}

fn add_repeat_resolution_stages_with(
    stages: &mut StageManager<AssemblyContext>,
    base: &InfoTree,
    overlays: &[InfoTree],
    preliminary: bool,
    factory: &impl AssemblyStageFactory,
) -> io::Result<()> {
    use crate::common::modules::path_extend::pipeline::launcher::PathExtendLauncher;

    let mut series_analysis = String::new();
    for config in std::iter::once(base).chain(overlays.iter()) {
        if let Some(value) = config.get_optional("series_analysis")? {
            series_analysis = value;
        }
    }
    if !series_analysis.is_empty() {
        stages.add(SeriesAnalysis::new(series_analysis.into()));
    }

    let repeat = RepeatResolutionConfig::load(base, overlays)?;
    add_paired_library_stages_with(stages, base, overlays, preliminary, factory)?;
    stages.add(RepeatResolution::new(
        preliminary,
        repeat,
        PathExtendLauncher,
    ));
    Ok(())
}

pub fn add_construction_stages(
    stages: &mut StageManager<AssemblyContext>,
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<()> {
    add_construction_stages_with(stages, context, base, overlays, &SerialStages)
}

fn add_construction_stages_with(
    stages: &mut StageManager<AssemblyContext>,
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
    factory: &impl AssemblyStageFactory,
) -> io::Result<()> {
    let mode = context.launch.mode;
    let mut params = ConstructionConfig::load(base)?;
    for overlay in overlays {
        params.apply_overlay(overlay)?;
    }
    stages.add(factory.construction(params, mode));
    if !mode.is_metagenomic_pipeline() {
        let mut filler = GenomicInfoFiller::load(base)?;
        for overlay in overlays {
            filler.apply_overlay(overlay)?;
        }
        stages.add(filler);
    }
    Ok(())
}

pub fn build_initial_stages(
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<StageManager<AssemblyContext>> {
    build_initial_stages_with(context, base, overlays, &SerialStages)
}

fn build_initial_stages_with(
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
    factory: &impl AssemblyStageFactory,
) -> io::Result<StageManager<AssemblyContext>> {
    let mut stages = StageManager::new(context.launch.saves_policy());
    stages.add(ReadConversion);
    if context
        .launch
        .dataset
        .reads
        .libraries()
        .iter()
        .any(|lib| lib.is_assembly_graph())
    {
        stages.add(LoadGraph);
    } else {
        add_construction_stages_with(&mut stages, context, base, overlays, factory)?;
    }
    Ok(stages)
}

use super::contig_output_stage::{
    ContigOutput, ContigOutputConfig, Kind, OutputList, PlasmidOutputState,
};
use crate::common::{configs::launch_info::PipelineType, library::library_fwd::LibraryType};

const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

fn get_preliminary_stage_output(config: &ContigOutputConfig) -> OutputList {
    OutputList::from([
        (Kind::GfaGraph, "strain_graph".into()),
        (Kind::FinalContigs, config.contigs_name.clone()),
    ])
}

fn get_non_final_stage_output() -> OutputList {
    OutputList::from([(Kind::BinaryContigs, "simplified_contigs".into())])
}

fn get_before_rr_output() -> OutputList {
    OutputList::from([
        (Kind::GfaGraph, "assembly_graph_after_simplification".into()),
        (Kind::EdgeSequences, "before_rr".into()),
    ])
}

fn get_final_stage_output(config: &ContigOutputConfig) -> OutputList {
    OutputList::from([
        (Kind::EdgeSequences, "before_rr".into()),
        (Kind::GfaGraph, "assembly_graph_with_scaffolds".into()),
        (Kind::FastgGraph, "assembly_graph".into()),
        (Kind::FinalContigs, config.contigs_name.clone()),
        (Kind::Scaffolds, config.scaffolds_name.clone()),
    ])
}

fn get_metaplasmid_output(config: &ContigOutputConfig, cutoff: usize) -> OutputList {
    let name = format!("{}{cutoff:_>4}", config.contigs_name);
    OutputList::from([(Kind::PlasmidContigs, name)])
}

fn add_metaplasmid_stages(
    stages: &mut StageManager<AssemblyContext>,
    base: &InfoTree,
    overlays: &[InfoTree],
    config: &PlasmidConfig,
    output: &ContigOutputConfig,
    state: &Rc<RefCell<PlasmidOutputState>>,
) -> io::Result<()> {
    use crate::common::modules::path_extend::pipeline::launcher::PathExtendLauncher;

    let output_stage = |cutoff| {
        ContigOutput::new(
            get_metaplasmid_output(output, cutoff),
            output.clone(),
            "SPAdes",
            PACKAGE_VERSION.trim(),
        )
        .with_plasmid_state(Rc::clone(state))
    };
    let repeat = RepeatResolutionConfig::load(base, overlays)?;
    stages.add(output_stage(0));
    let mut cutoff = config.additive_step;
    while cutoff < 600 {
        stages.add(ChromosomeRemoval::new(
            cutoff,
            config.clone(),
            Rc::clone(state),
        ));
        stages.add(RepeatResolution::new(
            false,
            repeat.clone(),
            PathExtendLauncher,
        ));
        stages.add(output_stage(cutoff));
        let next = cutoff
            .saturating_add(config.additive_step)
            .max((cutoff as f64 * config.relative_step) as usize);
        if next <= cutoff {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "metaextrachromosomal coverage cutoff must increase",
            ));
        }
        cutoff = next;
    }
    Ok(())
}

fn meta_compatible_libraries(context: &AssemblyContext) -> bool {
    let libraries = context.launch.dataset.reads.libraries();
    if libraries.len() > 2 {
        return false;
    }
    let paired = libraries
        .iter()
        .filter(|lib| lib.library_type() == LibraryType::PairedEnd)
        .count();
    let long = libraries
        .iter()
        .filter(|lib| {
            matches!(
                lib.library_type(),
                LibraryType::TslReads | LibraryType::PacBioReads | LibraryType::NanoporeReads
            )
        })
        .count();
    paired == 1 && long <= 1
}

pub fn build_assembly_stages(
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<StageManager<AssemblyContext>> {
    build_assembly_stages_with(context, base, overlays, &SerialStages)
}

pub(crate) fn build_assembly_stages_with(
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
    factory: &impl AssemblyStageFactory,
) -> io::Result<StageManager<AssemblyContext>> {
    build_stages(context, base, overlays, factory, true)
}

pub(crate) fn build_library_assembly_stages(
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<StageManager<AssemblyContext>> {
    build_stages(context, base, overlays, &SerialStages, false)
}

fn build_stages(
    context: &AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
    factory: &impl AssemblyStageFactory,
    write_output_files: bool,
) -> io::Result<StageManager<AssemblyContext>> {
    let launch = &context.launch;
    let libraries = launch.dataset.reads.libraries();
    let has_graph_input = libraries.iter().any(|lib| lib.is_assembly_graph());
    let hmm = HmmMatchingConfig::load(base, overlays)?;

    if launch.mode == PipelineType::Meta && !meta_compatible_libraries(context) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "metaSPAdes requires a paired-end library and at most one supported long-read library",
        ));
    }
    if has_graph_input && launch.mode != PipelineType::Metaextrachromosomal && hmm.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "assembly graph input requires the metaextrachromosomal or BGC pipeline",
        ));
    }
    let mut stages = build_initial_stages_with(context, base, overlays, factory)?;
    let output_config = ContigOutputConfig::load(base, overlays)?;
    let version = PACKAGE_VERSION.trim();
    if !has_graph_input {
        add_graph_simplification_stages_with(&mut stages, context, base, overlays, factory)?;
        if write_output_files {
            let outputs = if launch.main_iteration {
                get_before_rr_output()
            } else {
                get_non_final_stage_output()
            };
            stages.add(ContigOutput::new(
                outputs,
                output_config.clone(),
                "SPAdes",
                version,
            ));
        }
    }
    if launch.main_iteration {
        let plasmid = if matches!(
            launch.mode,
            PipelineType::Plasmid | PipelineType::Metaextrachromosomal
        ) {
            Some(PlasmidConfig::load(base, overlays)?.ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing plasmid settings")
            })?)
        } else {
            None
        };
        let plasmid_state = Rc::new(RefCell::new(PlasmidOutputState::default()));
        if launch.mode == PipelineType::Plasmid {
            let config = plasmid.as_ref().expect("plasmid settings were loaded");
            stages.add(ChromosomeRemoval::new(
                0,
                config.clone(),
                Rc::clone(&plasmid_state),
            ));
        }
        if libraries.iter().any(|lib| lib.is_hybrid_lib()) {
            stages.add(HybridLibrariesAligning::from_info(base, overlays)?);
        }
        if launch.rr_enable {
            add_repeat_resolution_stages_with(&mut stages, base, overlays, false, factory)?;
        }
        if launch.mode == PipelineType::Metaextrachromosomal {
            let config = plasmid.as_ref().expect("plasmid settings were loaded");
            add_metaplasmid_stages(
                &mut stages,
                base,
                overlays,
                config,
                &output_config,
                &plasmid_state,
            )?;
        } else if write_output_files {
            stages.add(ContigOutput::new(
                get_final_stage_output(&output_config),
                output_config,
                "SPAdes",
                version,
            ));
        }
        if let Some(hmm) = hmm {
            let options = RepeatResolutionConfig::load(base, overlays)?
                .pe_params
                .param_set
                .scaffolder_options;
            stages.add(DomainGraphConstruction::new(hmm, options));
        }
    }
    Ok(stages)
}

pub fn assemble_genome(
    context: &mut AssemblyContext,
    base: &InfoTree,
    overlays: &[InfoTree],
) -> io::Result<()> {
    SerialTimeTrace::from_info(&context.launch, base, overlays)?.run(|| {
        let mut stages = build_assembly_stages(context, base, overlays)?;
        if stages.saves_policy().enabled_any_checkpoint() {
            std::fs::create_dir_all(stages.saves_policy().saves_path())?;
        }
        let entry = context.launch.entry_point.clone();
        stages.run(context, Some(&entry))?;
        context
            .launch
            .dataset
            .write_lib_data(&context.launch.output_dir.join("final"))
    })
}
