// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};

use serde::Deserialize;

use crate::common::library::library::DataSet;

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
#[repr(u8)]
#[serde(rename_all = "snake_case")]
pub enum Strategy {
    AllReads = 1,
    MappedSquared = 2,
    #[serde(rename = "not_started")]
    AllExceptJustStarted = 3,
    MajorityOnly = 4,
}

pub struct CorrectorConfig {
    pub dataset: DataSet,
    pub work_dir: PathBuf,
    pub output_dir: PathBuf,
    pub max_nthreads: usize,
    pub strat: Strategy,
    pub polishing_aligner: PolishingAligner,
    pub log_filename: PathBuf,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum PolishingAligner {
    #[default]
    Bwa,
    BwaMem2,
    Minibwa,
}

impl PolishingAligner {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Bwa => "bwa",
            Self::BwaMem2 => "bwa-mem2",
            Self::Minibwa => "minibwa",
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConfigFile {
    dataset: PathBuf,
    #[serde(default = "current_directory")]
    work_dir: PathBuf,
    #[serde(default = "current_directory")]
    output_dir: PathBuf,
    #[serde(default = "one_thread")]
    max_nthreads: usize,
    strategy: Strategy,
    #[serde(default)]
    bwa: Option<PathBuf>,
    #[serde(default)]
    bwa_subcommand: bool,
    #[serde(default)]
    polishing_aligner: PolishingAligner,
    #[serde(default = "current_directory")]
    log_filename: PathBuf,
}

fn current_directory() -> PathBuf {
    ".".into()
}

fn one_thread() -> usize {
    1
}

impl CorrectorConfig {
    pub fn load(filename: impl AsRef<Path>) -> io::Result<Self> {
        let filename = filename.as_ref();
        let input = BufReader::new(File::open(filename)?);
        let file: ConfigFile = serde_yaml::from_reader(input).map_err(|error| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{}: {error}", filename.display()),
            )
        })?;
        let available = std::thread::available_parallelism().map_or(1, usize::from);
        if !file.bwa_subcommand
            && file
                .bwa
                .as_deref()
                .is_some_and(|path| path != Path::new("."))
        {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "external BWA paths are unsupported; select a bundled polishing_aligner",
            ));
        }
        Ok(Self {
            dataset: DataSet::from_path(file.dataset)?,
            work_dir: file.work_dir,
            output_dir: file.output_dir,
            max_nthreads: file.max_nthreads.min(available),
            strat: file.strategy,
            polishing_aligner: file.polishing_aligner,
            log_filename: file.log_filename,
        })
    }
}
