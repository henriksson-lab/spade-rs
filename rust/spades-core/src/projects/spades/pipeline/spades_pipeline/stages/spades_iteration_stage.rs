// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs, io,
    io::Write,
    path::{Path, PathBuf},
};

use crate::common::{
    configs::{config_common::InfoTree, launch_info::LaunchInfo},
    pipeline::stage::Checkpoints,
};

use super::super::{
    options_storage::{
        BASE_STAGE, CoverageCutoff, GAP_CLOSER_ENABLE_MIN_K, GridEngine, StrandSpecificity,
        WorkflowMode, WorkflowOptions,
    },
    process_cfg::{bool_to_str, copy_configs, process_spaces, substitute_params},
};

macro_rules! debruijn_assets {
    ($($name:literal),+ $(,)?) => {
        &[$(
            (
                $name,
                include_bytes!(concat!(
                    env!("CARGO_MANIFEST_DIR"),
                    "/../../spades/src/projects/spades/configs/",
                    $name
                )),
            ),
        )+]
    };
}

const DEBRUIJN_ASSETS: &[(&str, &[u8])] = debruijn_assets![
    "careful_mda_mode.info",
    "careful_mode.info",
    "config.info",
    "construction.info",
    "detail_info_printer.info",
    "distance_estimation.info",
    "hmm_mode.info",
    "isolate_mode.info",
    "large_genome_mode.info",
    "log.properties",
    "mda_mode.info",
    "meta_mode.info",
    "metaplasmid_mode.info",
    "metaviral_mode.info",
    "pe_params.info",
    "plasmid_mode.info",
    "rna_mode.info",
    "rnaviral_mode.info",
    "sewage_mode.info",
    "simplification.info",
    "toy.info",
    "toy.yaml",
];

pub fn copy_debruijn_configs(directory: &Path) -> io::Result<()> {
    fs::create_dir_all(directory)?;
    for (name, contents) in DEBRUIJN_ASSETS {
        fs::write(directory.join(name), contents)?;
    }
    Ok(())
}

pub(super) fn info_path(path: &Path) -> io::Result<String> {
    path.to_str().map(process_spaces).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a UTF-8 path", path.display()),
        )
    })
}

pub fn add_configs(
    command: &mut Vec<PathBuf>,
    configs_dir: &Path,
    mode: WorkflowMode,
    careful: bool,
    hmm_mode: bool,
) {
    command.extend(
        mode.config_overlays()
            .iter()
            .map(|name| configs_dir.join(name)),
    );
    if careful {
        let name = if mode == WorkflowMode::SingleCell {
            "careful_mda_mode.info"
        } else {
            "careful_mode.info"
        };
        command.push(configs_dir.join(name));
    }
    if hmm_mode {
        command.push(configs_dir.join("hmm_mode.info"));
    }
}

pub struct IterationStage {
    pub k: u8,
    pub previous_k: Option<u8>,
    pub last_one: bool,
}

impl IterationStage {
    pub fn prepare_config_spades(
        &self,
        filename: &Path,
        options: &WorkflowOptions,
        dataset_info: &Path,
        work_dir: &Path,
        entry_point: &str,
        sewage_matrix: Option<&Path>,
    ) -> io::Result<()> {
        let assembly = &options.assembly;
        let execution = &options.execution;
        let saves_dir = options.output_dir.join(format!("K{}/saves", self.k));
        let nonlocal = execution.grid.engine() != GridEngine::Local;
        let value = |flag: bool| bool_to_str(flag).to_owned();
        let mut parameters = vec![
            ("K", self.k.to_string()),
            ("dataset", info_path(dataset_info)?),
            ("output_base", info_path(&options.output_dir)?),
            ("tmp_dir", info_path(work_dir)?),
            ("use_additional_contigs", value(self.previous_k.is_some())),
            ("main_iteration", value(self.last_one)),
            ("entry_point", process_spaces(entry_point)),
            ("load_from", info_path(&saves_dir)?),
            (
                "developer_mode",
                value(execution.developer_mode.unwrap_or(false)),
            ),
            ("sewage", value(options.mode.is_sewage())),
            (
                "sewage_matrix",
                sewage_matrix
                    .map(info_path)
                    .transpose()?
                    .unwrap_or_else(|| "None".into()),
            ),
            (
                "time_tracer_enabled",
                value(execution.time_tracer.unwrap_or(false)),
            ),
            (
                "gap_closer_enable",
                value(self.last_one || self.k >= GAP_CLOSER_ENABLE_MIN_K),
            ),
            (
                "rr_enable",
                value(self.last_one && !assembly.disable_rr.unwrap_or(false)),
            ),
            ("gfa11", value(assembly.gfa11.unwrap_or(false))),
            (
                "frugal",
                value(assembly.frugal.unwrap_or(false) || nonlocal),
            ),
            ("max_threads", execution.threads().to_string()),
            ("max_memory", execution.memory_gib().to_string()),
            ("save_gp", value(assembly.save_graph_pack.unwrap_or(false))),
        ];
        if let Some(previous) = self.previous_k {
            let path = options
                .output_dir
                .join(format!("K{previous}/simplified_contigs"));
            parameters.push(("additional_contigs", info_path(&path)?));
        }
        if let Some(checkpoints) = &execution.checkpoints {
            let setting = match checkpoints {
                Checkpoints::None => "none",
                Checkpoints::All => "all",
                Checkpoints::Last => "last",
                Checkpoints::Stage(id) => id,
            };
            parameters.push(("checkpoints", process_spaces(setting)));
        }
        if !self.last_one {
            parameters.push(("correct_mismatches", value(false)));
        }
        let cutoff = assembly.coverage_cutoff.unwrap_or_default();
        parameters.push((
            "use_coverage_threshold",
            value(cutoff != CoverageCutoff::Off),
        ));
        match cutoff {
            CoverageCutoff::Off => (),
            CoverageCutoff::Auto => parameters.push(("coverage_threshold", "0.0".into())),
            CoverageCutoff::Fixed(cutoff) => {
                parameters.push(("coverage_threshold", cutoff.to_string()));
            }
        }
        if let Some(cutoff) = assembly.hidden_coverage_cutoff {
            parameters.push(("lcer_enabled", value(true)));
            parameters.push(("lcer_coverage_threshold", cutoff.to_string()));
        }
        if let Some(path) = &assembly.series_analysis {
            parameters.push(("series_analysis", info_path(path)?));
        }
        if let Some(aligner) = assembly.graph_aligner {
            let config = InfoTree::from_path(filename)?;
            if LaunchInfo::configured_graph_aligner(&config).ok().flatten() != Some(aligner) {
                // The old setting may come from an included template.
                let mut file = fs::OpenOptions::new().append(true).open(filename)?;
                writeln!(file, "\ngraph_aligner {}", aligner.as_str())?;
            }
        }
        if let Some(enabled) = execution.stage_diagnostics {
            if InfoTree::from_path(filename)?.contains_direct("stage_diagnostics") {
                parameters.push(("stage_diagnostics", value(enabled)));
            } else {
                let mut file = fs::OpenOptions::new().append(true).open(filename)?;
                writeln!(file, "\nstage_diagnostics {}", bool_to_str(enabled))?;
            }
        }
        substitute_params(filename, parameters)
    }

    pub fn generate_config(
        &self,
        options: &WorkflowOptions,
        dataset_info: &Path,
        work_dir: &Path,
        entry_point: &str,
        hmm_paths: &[PathBuf],
        sewage_matrix: Option<&Path>,
    ) -> io::Result<Vec<PathBuf>> {
        let directory = options.output_dir.join(format!("K{}/configs", self.k));
        if entry_point == BASE_STAGE {
            if let Some(configs) = &options.execution.configs_dir {
                copy_configs(&configs.join("debruijn"), &directory)?;
            } else {
                copy_debruijn_configs(&directory)?;
            }
        }
        prepare_config_construction(&directory.join("construction.info"), options)?;
        prepare_config_rnaspades(&directory.join("rna_mode.info"), options)?;
        prepare_config_bgcspades(&directory.join("hmm_mode.info"), options.mode, hmm_paths)?;

        let base = directory.join("config.info");
        self.prepare_config_spades(
            &base,
            options,
            dataset_info,
            work_dir,
            entry_point,
            sewage_matrix,
        )?;
        let mut command = vec![base];
        add_configs(
            &mut command,
            &directory,
            options.mode,
            options.correction.careful.unwrap_or(false),
            !hmm_paths.is_empty(),
        );
        Ok(command)
    }
}

fn prepare_config_construction(filename: &Path, options: &WorkflowOptions) -> io::Result<()> {
    let mut parameters = Vec::new();
    if let Some(size) = options.execution.read_buffer_size.filter(|&size| size != 0) {
        parameters.push(("read_buffer_size", size.to_string()));
    }
    if let Some(threshold) = options.assembly.read_coverage_threshold {
        parameters.push(("read_cov_threshold", threshold.to_string()));
    }
    if parameters.is_empty() {
        return Ok(());
    }
    substitute_params(filename, parameters)
}

fn prepare_config_rnaspades(filename: &Path, options: &WorkflowOptions) -> io::Result<()> {
    if !options.mode.is_rna() {
        return Ok(());
    }
    let strand = options.assembly.strand_specificity;
    let enabled = matches!(strand, Some(StrandSpecificity::Fr | StrandSpecificity::Rf));
    let antisense = strand == Some(StrandSpecificity::Rf);
    substitute_params(
        filename,
        [
            ("ss_enabled", bool_to_str(enabled).to_owned()),
            ("antisense", bool_to_str(antisense).to_owned()),
        ],
    )
}

fn prepare_config_bgcspades(
    filename: &Path,
    mode: WorkflowMode,
    hmms: &[PathBuf],
) -> io::Result<()> {
    if hmms.is_empty() {
        return Ok(());
    }
    let list = hmms
        .iter()
        .map(|path| {
            path.to_str().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid HMM path {}", path.display()),
                )
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    let mut parameters = vec![("set_of_hmms", process_spaces(&list.join(",")))];
    if mode == WorkflowMode::Biosynthetic {
        parameters.extend([
            ("component_size_part", "1".into()),
            ("set_copynumber", "true".into()),
            ("start_only_from_tips", "true".into()),
        ]);
    }
    substitute_params(filename, parameters)
}
