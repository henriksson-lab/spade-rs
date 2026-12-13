// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::{self, File},
    io::{self, BufReader, Write},
    path::{self, Path, PathBuf},
};

use serde_yaml::{Mapping, Value};

use crate::{
    common::{
        configs::config_common::InfoTree,
        library::library_fwd::LibraryType,
        utils::{logger::workflow::eprintln, memory_limit::StageMemoryLimit},
    },
    projects::{hammer, ionhammer},
};

use super::super::{
    file_operations::write_input_dataset,
    options_storage::{
        DEFAULT_CORRECTION_ITERATIONS, InputLibrary, PhredOffset, WorkflowMode, WorkflowOptions,
    },
    process_cfg::{copy_configs, process_spaces, substitute_params},
    supplemetary::compress_all::compress_dataset_files,
};

pub const STAGE_START: &str = "ec_start";
pub const RUN_TOOL: &str = "ec_runtool";
pub const COMPRESS: &str = "ec_compress";
pub const STAGE_FINISH: &str = "ec_finish";

const BAYES_HAMMER_TEMPLATE: &[u8] =
    include_bytes!("../../../../../../../../spades/src/projects/hammer/configs/config.info");
const ION_HAMMER_TEMPLATE: &[u8] =
    include_bytes!("../../../../../../../../spades/src/projects/ionhammer/configs/ionhammer.cfg");

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Deserialize, serde::Serialize)]
pub enum CorrectionTool {
    BayesHammer,
    IonHammer,
}

impl CorrectionTool {
    pub fn binary_name(self) -> &'static str {
        match self {
            Self::BayesHammer => "spades-hammer",
            Self::IonHammer => "spades-ionhammer",
        }
    }

    fn config_subdir(self) -> &'static str {
        match self {
            Self::BayesHammer => "hammer",
            Self::IonHammer => "ionhammer",
        }
    }

    fn config_filename(self) -> &'static str {
        match self {
            Self::BayesHammer => "config.info",
            Self::IonHammer => "ionhammer.cfg",
        }
    }

    fn template(self) -> &'static [u8] {
        match self {
            Self::BayesHammer => BAYES_HAMMER_TEMPLATE,
            Self::IonHammer => ION_HAMMER_TEMPLATE,
        }
    }
}

/// A read-correction stage plan before writing files or choosing a scratch subdirectory.
#[derive(Clone, Debug)]
pub struct ErrorCorrectionPlan {
    pub tool: CorrectionTool,
    pub output_dir: PathBuf,
    pub corrected_dataset_yaml: PathBuf,
    source_dataset_yaml: PathBuf,
    template_root: Option<PathBuf>,
    temporary_root: PathBuf,
    to_correct: Vec<InputLibrary>,
    dont_correct: Vec<InputLibrary>,
    max_threads: usize,
    max_memory_gib: usize,
    gzip_output: bool,
    qvoffset: Option<u8>,
    filter_singletons: bool,
    read_buffer_size: Option<usize>,
}

impl ErrorCorrectionPlan {
    /// The input libraries must already reflect the preprocessing plan. When
    /// supplied, the template root contains the hammer and ionhammer subdirectories.
    pub fn new(
        options: &WorkflowOptions,
        input_dataset_yaml: &Path,
        template_root: Option<&Path>,
        dataset: &[InputLibrary],
    ) -> Option<Self> {
        if !options.stages.correct_reads() {
            return None;
        }
        let tool = if options.correction.ion_torrent {
            CorrectionTool::IonHammer
        } else {
            CorrectionTool::BayesHammer
        };
        let output_dir = options.output_dir.join("corrected");
        let (dont_correct, to_correct) = dataset
            .iter()
            .cloned()
            .partition(|library| correction_can_skip_library(library.kind));
        let qvoffset = match options.correction.phred_offset {
            Some(PhredOffset::Explicit(offset)) if offset != 0 => Some(offset),
            _ => None,
        };
        Some(Self {
            tool,
            corrected_dataset_yaml: output_dir.join("corrected.yaml"),
            output_dir,
            source_dataset_yaml: input_dataset_yaml.to_owned(),
            template_root: template_root.map(Path::to_owned),
            temporary_root: options.tmp_dir(),
            to_correct,
            dont_correct,
            max_threads: options.execution.threads(),
            max_memory_gib: options.execution.memory_gib(),
            gzip_output: !options.correction.disable_gzip_output.unwrap_or_default(),
            qvoffset,
            filter_singletons: options.mode.is_meta() || options.mode == WorkflowMode::LargeGenome,
            read_buffer_size: options.execution.read_buffer_size.filter(|&size| size != 0),
        })
    }

    pub fn config_path(&self) -> PathBuf {
        self.output_dir
            .join("configs")
            .join(self.tool.config_filename())
    }

    /// Writes the same input manifests and tool config used for an ordinary run.
    pub fn prepare(&self) -> io::Result<PreparedErrorCorrection> {
        fs::create_dir_all(&self.output_dir)?;
        fs::create_dir_all(&self.temporary_root)?;
        let working_dir = tempfile::Builder::new()
            .prefix("hammer_")
            .tempdir_in(&self.temporary_root)?;
        let dataset = self.prepare_datasets()?;
        let config_path = self.config_path();
        let configs = self.output_dir.join("configs");
        if let Some(template_root) = self.template_root.as_deref() {
            copy_configs(&template_root.join(self.tool.config_subdir()), &configs)?;
        } else {
            fs::create_dir_all(&configs)?;
            fs::write(&config_path, self.tool.template())?;
        }

        let working_dir_abs = path::absolute(working_dir.path())?;
        match self.tool {
            CorrectionTool::BayesHammer => {
                self.prepare_config_bh(&config_path, &dataset, &working_dir_abs)?;
            }
            CorrectionTool::IonHammer => {
                self.prepare_config_ih(&config_path, &dataset, &working_dir_abs)?;
            }
        }
        let _ = working_dir.keep();
        Ok(self.prepared(config_path, working_dir_abs))
    }

    /// Reloads a generated plan for an existing correction or compression checkpoint.
    pub fn resume(&self) -> io::Result<PreparedErrorCorrection> {
        let config_path = self.config_path();
        let working_dir = match self.tool {
            CorrectionTool::BayesHammer => {
                InfoTree::from_path(&config_path)?.get("input_working_dir")?
            }
            CorrectionTool::IonHammer => {
                let config: Mapping = read_yaml(&config_path)?;
                config
                    .get("working_dir")
                    .and_then(Value::as_str)
                    .map(PathBuf::from)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "IonHammer config is missing a working directory path",
                        )
                    })?
            }
        };
        Ok(self.prepared(config_path, working_dir))
    }

    fn prepared(&self, config_path: PathBuf, working_dir: PathBuf) -> PreparedErrorCorrection {
        PreparedErrorCorrection {
            tool: self.tool,
            config_path,
            working_dir,
            output_dir: self.output_dir.clone(),
            corrected_dataset_yaml: self.corrected_dataset_yaml.clone(),
            not_used_dataset_yaml: self.not_used_dataset_path(),
            max_threads: self.max_threads,
            gzip_output: self.gzip_output,
        }
    }

    fn not_used_dataset_path(&self) -> Option<PathBuf> {
        (!self.dont_correct.is_empty()).then(|| self.output_dir.join("dont_correct.yaml"))
    }

    fn prepare_datasets(&self) -> io::Result<PathBuf> {
        if let Some(skipped) = self.not_used_dataset_path() {
            let dataset = self.output_dir.join("to_correct.yaml");
            write_input_dataset(&dataset, &self.to_correct)?;
            write_input_dataset(&skipped, &self.dont_correct)?;
            path::absolute(dataset)
        } else {
            path::absolute(&self.source_dataset_yaml)
        }
    }

    fn prepare_config_bh(
        &self,
        filename: &Path,
        dataset: &Path,
        working_dir: &Path,
    ) -> io::Result<()> {
        let output = path::absolute(&self.output_dir)?;
        let threads = self.max_threads.to_string();
        let mut variables = vec![
            ("dataset", info_path(dataset)?),
            ("input_working_dir", info_path(working_dir)?),
            ("output_dir", info_path(&output)?),
            (
                "general_max_iterations",
                DEFAULT_CORRECTION_ITERATIONS.to_string(),
            ),
            ("general_max_nthreads", threads.clone()),
            ("count_merge_nthreads", threads.clone()),
            ("bayes_nthreads", threads.clone()),
            ("expand_nthreads", threads.clone()),
            ("correct_nthreads", threads),
            ("general_hard_memory_limit", self.max_memory_gib.to_string()),
        ];
        if let Some(qvoffset) = self.qvoffset {
            variables.push(("input_qvoffset", qvoffset.to_string()));
        }
        if self.filter_singletons {
            variables.push(("count_filter_singletons", "1".into()));
        }
        if let Some(buffer_size) = self.read_buffer_size {
            variables.push(("count_split_buffer", buffer_size.to_string()));
        }
        substitute_params(filename, variables)
    }

    fn prepare_config_ih(
        &self,
        filename: &Path,
        dataset: &Path,
        working_dir: &Path,
    ) -> io::Result<()> {
        let mut config: Mapping = read_yaml(filename)?;
        let output = path::absolute(&self.output_dir)?;
        for (key, value) in [
            ("dataset", yaml_path(dataset)?),
            ("working_dir", yaml_path(working_dir)?),
            ("output_dir", yaml_path(&output)?),
            ("hard_memory_limit", Value::from(self.max_memory_gib)),
            ("max_nthreads", Value::from(self.max_threads)),
        ] {
            config.insert(Value::from(key), value);
        }
        let file = File::create(filename)?;
        serde_yaml::to_writer(file, &config).map_err(invalid_yaml)
    }
}

/// A materialized correction stage, with independently runnable tool and compression steps.
#[derive(Clone, Debug, serde::Deserialize, serde::Serialize)]
pub struct PreparedErrorCorrection {
    pub tool: CorrectionTool,
    pub config_path: PathBuf,
    pub working_dir: PathBuf,
    pub output_dir: PathBuf,
    pub corrected_dataset_yaml: PathBuf,
    pub not_used_dataset_yaml: Option<PathBuf>,
    pub max_threads: usize,
    pub gzip_output: bool,
}

impl PreparedErrorCorrection {
    pub fn run_tool(&self) -> io::Result<()> {
        self.run_tool_with_limits(false)
    }

    pub(crate) fn run_tool_with_limits(&self, in_process: bool) -> io::Result<()> {
        match self.tool {
            CorrectionTool::BayesHammer => {
                eprintln!("BayesHammer");
                eprintln!("Loading config from {}", self.config_path.display());
                let mut config =
                    hammer::config_struct_hammer::HammerConfig::from_path(&self.config_path)?;
                let memory =
                    usize::try_from(config.general_hard_memory_limit).map_err(io::Error::other)?;
                let _limit = StageMemoryLimit::set(memory, in_process)?;
                hammer::main::run(&mut config)
            }
            CorrectionTool::IonHammer => {
                eprintln!("IonHammer");
                eprintln!("Loading config from {}", self.config_path.display());
                let mut config =
                    ionhammer::config_struct::HammerConfig::from_path(&self.config_path)?;
                let _limit = StageMemoryLimit::set(config.hard_memory_limit as usize, in_process)?;
                ionhammer::main::run(&mut config)
            }
        }
    }

    pub fn compress(&self, log: &mut dyn Write) -> io::Result<()> {
        if self.compression_complete()? {
            return Ok(());
        }
        compress_dataset_files(
            &self.corrected_dataset_yaml,
            self.max_threads,
            log,
            self.not_used_dataset_yaml.as_deref(),
            &self.output_dir,
            self.gzip_output,
        )
    }

    fn compression_complete(&self) -> io::Result<bool> {
        if !self.gzip_output && self.not_used_dataset_yaml.is_none() {
            return Ok(false);
        }
        let corrected: Vec<Value> = read_yaml(&self.corrected_dataset_yaml)?;
        let skipped: Vec<Value> = self
            .not_used_dataset_yaml
            .as_deref()
            .map(read_yaml)
            .transpose()?
            .unwrap_or_default();
        if !corrected.ends_with(&skipped) {
            return Ok(false);
        }
        if !self.gzip_output {
            return Ok(true);
        }
        let fixed = &corrected[..corrected.len() - skipped.len()];
        Ok(fixed.iter().all(compressed_reads_available))
    }
}

fn correction_can_skip_library(kind: LibraryType) -> bool {
    matches!(
        kind,
        LibraryType::PacBioReads
            | LibraryType::SangerReads
            | LibraryType::NanoporeReads
            | LibraryType::TrustedContigs
            | LibraryType::UntrustedContigs
            | LibraryType::FlRnaReads
    )
}

fn compressed_reads_available(library: &Value) -> bool {
    library.as_mapping().is_some_and(|library| {
        library
            .iter()
            .filter(|(key, _)| key.as_str().is_some_and(|key| key.ends_with("reads")))
            .all(|(_, reads)| {
                reads.as_sequence().is_some_and(|reads| {
                    reads.iter().all(|read| {
                        read.as_str()
                            .is_some_and(|read| read.ends_with(".gz") && Path::new(read).is_file())
                    })
                })
            })
    })
}

fn info_path(path: &Path) -> io::Result<String> {
    path.to_str()
        .map(process_spaces)
        .ok_or_else(|| invalid_path(path))
}

fn yaml_path(path: &Path) -> io::Result<Value> {
    path.to_str()
        .map(Value::from)
        .ok_or_else(|| invalid_path(path))
}

fn invalid_path(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        format!("{} is not a UTF-8 path", path.display()),
    )
}

fn invalid_yaml(error: serde_yaml::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

fn read_yaml<T: serde::de::DeserializeOwned>(filename: &Path) -> io::Result<T> {
    serde_yaml::from_reader(BufReader::new(File::open(filename)?)).map_err(invalid_yaml)
}
