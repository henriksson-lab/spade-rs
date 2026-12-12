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

use super::{
    super::{
        options_storage::WorkflowOptions,
        process_cfg::copy_configs,
        supplemetary::correction_iteration_script::{self, AssemblyType},
    },
    spades_stage::SpadesOutputFiles,
};

pub const STAGE_START: &str = "mc_start";
pub const CORRECT_CONTIGS: &str = "mc_contigs";
pub const CORRECT_SCAFFOLDS: &str = "mc_scaffolds";
pub const STAGE_FINISH: &str = "mc_finish";

const CORRECTOR_CONFIG: &[u8] =
    include_bytes!("../../../../../../../../spades/src/projects/corrector/configs/corrector.info");
const CORRECTOR_LOG: &[u8] =
    include_bytes!("../../../../../../../../spades/src/projects/corrector/configs/log.properties");

pub struct CorrectionStage {
    pub iterations: [CorrectionIterationStage; 2],
}

impl CorrectionStage {
    /// The mismatch corrector maps the processed reads from the original dataset.
    pub fn new(
        options: &WorkflowOptions,
        files: &SpadesOutputFiles,
        input_dataset_yaml: &Path,
        bwa: &Path,
        template_root: Option<&Path>,
    ) -> Option<Self> {
        if !options.stages.assemble() || !options.correction.mismatch_correction.unwrap_or_default()
        {
            return None;
        }
        let temporary_root = options.tmp_dir();
        let iteration = |assembly_type: AssemblyType, corrected: &Path, assembled: &Path| {
            CorrectionIterationStage {
                assembly_type,
                corrected: corrected.to_owned(),
                assembled: assembled.to_owned(),
                output_dir: options.output_dir.clone(),
                input_dataset_yaml: input_dataset_yaml.to_owned(),
                temporary_root: temporary_root.clone(),
                template_root: template_root.map(Path::to_owned),
                max_threads: options.execution.threads(),
                bwa: bwa.to_owned(),
                bwa_subcommand: false,
            }
        };
        Some(Self {
            iterations: [
                iteration(
                    AssemblyType::Contigs,
                    &files.result_contigs,
                    &files.assembled_contigs,
                ),
                iteration(
                    AssemblyType::Scaffolds,
                    &files.result_scaffolds,
                    &files.assembled_scaffolds,
                ),
            ],
        })
    }

    pub fn prepare(&self) -> io::Result<[PreparedCorrectionIteration; 2]> {
        Ok([self.iterations[0].prepare()?, self.iterations[1].prepare()?])
    }

    pub fn with_bwa_subcommand(mut self, enabled: bool) -> Self {
        for iteration in &mut self.iterations {
            iteration.bwa_subcommand = enabled;
        }
        self
    }
}

pub struct CorrectionIterationStage {
    pub assembly_type: AssemblyType,
    pub corrected: PathBuf,
    pub assembled: PathBuf,
    output_dir: PathBuf,
    input_dataset_yaml: PathBuf,
    temporary_root: PathBuf,
    template_root: Option<PathBuf>,
    max_threads: usize,
    bwa: PathBuf,
    bwa_subcommand: bool,
}

impl CorrectionIterationStage {
    pub fn short_name(&self) -> &'static str {
        match self.assembly_type {
            AssemblyType::Contigs => CORRECT_CONTIGS,
            AssemblyType::Scaffolds => CORRECT_SCAFFOLDS,
        }
    }

    pub fn config_path(&self) -> PathBuf {
        self.corrector_output_dir().join("configs/corrector.info")
    }

    fn corrector_output_dir(&self) -> PathBuf {
        self.output_dir
            .join("mismatch_corrector")
            .join(self.assembly_type.as_str())
    }

    pub fn prepare(&self) -> io::Result<PreparedCorrectionIteration> {
        let config_path = self.config_path();
        let configs = self.corrector_output_dir().join("configs");
        if let Some(template_root) = self.template_root.as_deref() {
            copy_configs(&template_root.join("corrector"), &configs)?;
        } else {
            fs::create_dir_all(&configs)?;
            fs::write(&config_path, CORRECTOR_CONFIG)?;
            fs::write(configs.join("log.properties"), CORRECTOR_LOG)?;
        }

        fs::create_dir_all(&self.temporary_root)?;
        let working_dir = tempfile::Builder::new()
            .prefix("corrector_")
            .tempdir_in(&self.temporary_root)?;
        let work_path = path::absolute(working_dir.path())?;
        self.prepare_config_corr(&config_path, &work_path)?;
        let _ = working_dir.keep();
        Ok(self.prepared(config_path, work_path))
    }

    /// Reopens an existing config and recovers its scratch path.
    pub fn resume(&self) -> io::Result<PreparedCorrectionIteration> {
        let config_path = self.config_path();
        let mut config = read_config(&config_path)?;
        let working_dir = config
            .get("work_dir")
            .and_then(Value::as_str)
            .map(PathBuf::from)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "corrector config is missing a work_dir path",
                )
            })?;
        if self.bwa_subcommand && self.configure_bwa(&mut config)? {
            serde_yaml::to_writer(File::create(&config_path)?, &config).map_err(invalid_yaml)?;
        }
        Ok(self.prepared(config_path, working_dir))
    }

    fn prepared(&self, config_path: PathBuf, working_dir: PathBuf) -> PreparedCorrectionIteration {
        PreparedCorrectionIteration {
            assembly_type: self.assembly_type,
            short_name: self.short_name(),
            corrected: self.corrected.clone(),
            assembled: self.assembled.clone(),
            output_dir: self.output_dir.clone(),
            corrector_output_dir: self.corrector_output_dir(),
            config_path,
            working_dir,
        }
    }

    fn prepare_config_corr(&self, filename: &Path, working_dir: &Path) -> io::Result<()> {
        let mut config = read_config(filename)?;
        let dataset = path::absolute(&self.input_dataset_yaml)?;
        let output = path::absolute(self.corrector_output_dir())?;
        for (key, value) in [
            ("dataset", yaml_path(&dataset)?),
            ("output_dir", yaml_path(&output)?),
            ("work_dir", yaml_path(working_dir)?),
            ("max_nthreads", Value::from(self.max_threads)),
        ] {
            config.insert(Value::from(key), value);
        }
        self.configure_bwa(&mut config)?;
        serde_yaml::to_writer(File::create(filename)?, &config).map_err(invalid_yaml)
    }

    fn configure_bwa(&self, config: &mut Mapping) -> io::Result<bool> {
        let bwa = yaml_path(&path::absolute(&self.bwa)?)?;
        let subcommand = Value::from(self.bwa_subcommand);
        let changed =
            config.get("bwa") != Some(&bwa) || config.get("bwa_subcommand") != Some(&subcommand);
        if changed {
            config.insert(Value::from("bwa"), bwa);
            config.insert(Value::from("bwa_subcommand"), subcommand);
        }
        Ok(changed)
    }
}

pub struct PreparedCorrectionIteration {
    pub assembly_type: AssemblyType,
    pub short_name: &'static str,
    pub corrected: PathBuf,
    pub assembled: PathBuf,
    pub output_dir: PathBuf,
    pub corrector_output_dir: PathBuf,
    pub config_path: PathBuf,
    pub working_dir: PathBuf,
}

impl PreparedCorrectionIteration {
    pub fn run(&self, log: &mut dyn Write) -> io::Result<()> {
        if let Some(misc) = self.assembled.parent() {
            fs::create_dir_all(misc)?;
        }
        correction_iteration_script::main(
            &self.corrected,
            &self.assembled,
            self.assembly_type,
            &self.output_dir,
            log,
        )
    }

    pub fn cleanup_paths(&self) -> [PathBuf; 2] {
        [
            self.corrector_output_dir.join("tmp"),
            self.working_dir.clone(),
        ]
    }
}

fn read_config(filename: &Path) -> io::Result<Mapping> {
    serde_yaml::from_reader(BufReader::new(File::open(filename)?)).map_err(invalid_yaml)
}

fn yaml_path(path: &Path) -> io::Result<Value> {
    path.to_str().map(Value::from).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a UTF-8 path", path.display()),
        )
    })
}

fn invalid_yaml(error: serde_yaml::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}
