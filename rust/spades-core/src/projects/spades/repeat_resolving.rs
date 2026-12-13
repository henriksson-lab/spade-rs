// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::io;
use std::path::Path;

use crate::common::assembly_graph::stats::picture_dump::InfoPrinterPos;
use crate::common::configs::{
    config_common::InfoTree,
    launch_info::{Dataset, LaunchInfo},
    pe_config_struct::MainPeParamsT,
};
use crate::common::math::xmath;
use crate::common::modules::path_extend::pipeline::launch_support::{
    PathExtendLaunch, PathExtendParamsContainer, StrandSpecificity,
};
use crate::common::pipeline::{
    assembly_context::AssemblyContext,
    graph_pack::GraphPack,
    graph_pack_helpers::ensure_debug_info,
    stage::{AssemblyStage, SavesPolicy, StageContext, checkpoint_prefix, save_stage_directory},
};
use crate::common::utils::logger::logger_impl::Level;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ResolvingMode {
    None,
    #[default]
    PathExtend,
}

#[derive(Clone)]
pub struct RepeatResolutionConfig {
    pub mode: ResolvingMode,
    pub pe_params: MainPeParamsT,
    pub preliminary_pe_params: Option<MainPeParamsT>,
    pub strand_specificity: StrandSpecificity,
    pub avoid_rc_connections: bool,
    pub use_scaffolder: bool,
}

impl RepeatResolutionConfig {
    pub fn load(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let pe = base.child("pe").ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "missing path extension configuration",
            )
        })?;
        let mut config = Self {
            mode: ResolvingMode::default(),
            pe_params: MainPeParamsT::from_info(pe)?,
            preliminary_pe_params: None,
            strand_specificity: StrandSpecificity::default(),
            avoid_rc_connections: true,
            use_scaffolder: true,
        };
        config.apply_options(base)?;
        for tree in overlays {
            config.apply_overlay(tree)?;
        }
        Ok(config)
    }

    pub fn apply_overlay(&mut self, tree: &InfoTree) -> io::Result<()> {
        if let Some(pe) = tree.child("pe") {
            self.pe_params.apply_overlay(pe)?;
        }
        self.apply_options(tree)
    }

    fn apply_options(&mut self, tree: &InfoTree) -> io::Result<()> {
        if let Some(mode) = tree.get_optional::<String>("resolving_mode")? {
            self.mode = match mode.as_str() {
                "none" => ResolvingMode::None,
                "path_extend" => ResolvingMode::PathExtend,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid repeat resolving mode {mode}"),
                    ));
                }
            };
        }
        if let Some(value) = tree.get_optional("strand_specificity.ss_enabled")? {
            self.strand_specificity.ss_enabled = value;
        }
        if let Some(value) = tree.get_optional("strand_specificity.antisense")? {
            self.strand_specificity.antisense = value;
        }
        if let Some(value) = tree.get_optional("avoid_rc_connections")? {
            self.avoid_rc_connections = value;
        }
        if let Some(value) = tree.get_optional("use_scaffolder")? {
            self.use_scaffolder = value;
        }
        if let Some(preliminary) = tree.child("prelim_pe") {
            if self.preliminary_pe_params.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "prelim_pe can only be loaded once",
                ));
            }
            let mut params = self.pe_params.clone();
            params.apply_overlay(preliminary)?;
            self.preliminary_pe_params = Some(params);
        }
        Ok(())
    }
}

pub struct RepeatResolution<L> {
    preliminary: bool,
    config: RepeatResolutionConfig,
    launcher: L,
}

impl<L: PathExtendLaunch> RepeatResolution<L> {
    pub fn new(preliminary: bool, config: RepeatResolutionConfig, launcher: L) -> Self {
        Self {
            preliminary,
            config,
            launcher,
        }
    }

    fn pe_resolving(&mut self, launch: &LaunchInfo, pack: &mut GraphPack) -> io::Result<()> {
        let pe_config = if self.preliminary {
            self.config.preliminary_pe_params.as_ref().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "preliminary repeat resolution requires prelim_pe settings",
                )
            })?
        } else {
            &self.config.pe_params
        };
        let mut params = PathExtendParamsContainer::new(
            &launch.dataset,
            pe_config,
            &self.config.strand_specificity,
            &launch.output_dir,
            launch.mode,
            launch.mode.uneven_depth(),
            self.config.avoid_rc_connections,
            self.config.use_scaffolder,
        );
        // The native fallback scope includes leading and trailing spaces.
        params.debug_extenders = launch.log_properties.need_log(Level::Debug, " General ");
        params.stage_diagnostics = launch.stage_diagnostics;
        self.launcher.launch(&launch.dataset, &params, pack)
    }

    pub fn run_for_graph_pack(
        &mut self,
        launch: &LaunchInfo,
        pack: &mut GraphPack,
    ) -> io::Result<()> {
        if launch.developer_mode {
            ensure_debug_info(pack)?;
        }
        self.resolve(launch, pack)
    }

    fn resolve(&mut self, launch: &LaunchInfo, pack: &mut GraphPack) -> io::Result<()> {
        let no_valid_libraries = !has_valid_libs(&launch.dataset);
        if launch.rr_enable && no_valid_libraries && !launch.use_single_reads {
            eprintln!(
                "Insert size was not estimated for any paired library. Repeat resolution will be skipped."
            );
        }
        if (no_valid_libraries || self.config.mode == ResolvingMode::None)
            && !launch.use_single_reads
        {
            return Ok(());
        }
        if self.config.mode == ResolvingMode::PathExtend {
            self.pe_resolving(launch, pack)?;
        }
        Ok(())
    }
}

fn has_valid_libs(dataset: &Dataset) -> bool {
    dataset.reads.libraries().iter().any(|lib| {
        lib.is_repeat_resolvable()
            && (!lib.is_paired() || !xmath::eq(lib.data().mean_insert_size, 0.0))
    })
}

impl<L: PathExtendLaunch> AssemblyStage<AssemblyContext> for RepeatResolution<L> {
    fn name(&self) -> &str {
        if self.preliminary {
            "Preliminary Repeat Resolving"
        } else {
            "Repeat Resolving"
        }
    }

    fn id(&self) -> &str {
        if self.preliminary {
            "repeat_resolving_preliminary"
        } else {
            "repeat_resolving"
        }
    }

    fn load(
        &mut self,
        context: &mut AssemblyContext,
        from: &Path,
        prefix: Option<&str>,
    ) -> io::Result<()> {
        if self.preliminary {
            context.load_checkpoint(&checkpoint_prefix(from, prefix.unwrap_or(self.id()))?)?;
        }
        Ok(())
    }

    fn save(&self, context: &AssemblyContext, to: &Path, prefix: Option<&str>) -> io::Result<()> {
        if self.preliminary {
            save_stage_directory(to, prefix.unwrap_or(self.id()), |path| {
                context.save_checkpoint(path)
            })?;
        }
        Ok(())
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        if context.launch.developer_mode {
            context.prepare_for_drawing()?;
        }
        context.print_detail(InfoPrinterPos::BeforeRepeatResolution)?;
        self.resolve(&context.launch, &mut context.pack)
    }
}
