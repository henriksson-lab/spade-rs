// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{self, BufReader, Write},
    path::{Path, PathBuf, absolute},
};

use serde::{Deserialize, Serialize};
use tempfile::NamedTempFile;

use crate::{
    common::utils::{
        filesystem::file_limit::PreserveFileLimit, logger::workflow, memory_limit::StageMemoryLimit,
    },
    projects::spades::main::IterationConfig,
};

use super::{
    assemble_genome,
    spades_pipeline::{
        commands_parser::{
            Command, read_commands_from_yaml, shell_command, write_commands_to_sh,
            write_commands_to_yaml,
        },
        executors::{
            executor_base::{
                CommandDispatch, ExecutionOutcome, StageOutputFailure, first_incomplete_command,
            },
            executor_local, executor_mpi, executor_slurm,
        },
        file_operations::{
            absolute_input_path, check_dataset_reads, correct_dataset, materialize_bundled_test,
            read_input_dataset, relative2abs_paths, write_input_dataset,
        },
        options_storage::{
            BASE_STAGE, GridEngine, InputData, InputLibrary, ResumeMode, StagePoint,
            THRESHOLD_FOR_BREAKING_ADDITIONAL_CONTIGS, THRESHOLD_FOR_BREAKING_SCAFFOLDS,
            WorkflowMode, WorkflowOptions,
        },
        process_cfg::substitute_params,
        stages::{
            before_start_stage,
            correction_stage::{self, CorrectionStage},
            error_correction_stage::{self, ErrorCorrectionPlan, PreparedErrorCorrection},
            preprocess_reads_stage::{PreprocessReadStep, PreprocessReadsStage},
            spades_stage::{SpadesOutputFiles, SpadesStage},
        },
        supplemetary::{
            breaking_scaffolds_script,
            check_test_script::{self, TestMode},
            copy_files,
            correction_iteration_script::{self, AssemblyType},
            plasmid_glue, preprocess_contigs, preprocess_interlaced_reads,
        },
    },
};

pub const VERSION: &str =
    include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/../../spades/VERSION"));
const ACTIONS_FILE: &str = "workflow_actions.yaml";
const COMMANDS_FILE: &str = "run_spades.yaml";
const ORIGINAL_DATASET: &str = "workflow_input_dataset.yaml";

#[derive(Debug)]
pub enum WorkflowOutcome {
    Configured,
    Executed(ExecutionOutcome),
    Submitted(executor_slurm::Submission),
}

pub struct Runtime<'a> {
    /// Path to the public launcher for exported or distributed stage invocations.
    pub executable: Option<&'a Path>,
    pub binary_dir: &'a Path,
    pub hmm_paths: &'a [PathBuf],
    pub sewage_matrix: Option<&'a Path>,
    /// External BWA override from older library callers. Polishing requires a bundled backend.
    pub bwa: Option<&'a Path>,
    pub mpi: Option<&'a Path>,
    pub argv: Option<&'a [String]>,
}

#[derive(Deserialize, Serialize)]
enum Action {
    SplitInterlaced {
        args: PathBuf,
        destination: PathBuf,
    },
    PreprocessContigs {
        args: PathBuf,
        destination: PathBuf,
    },
    CorrectReads(PreparedErrorCorrection),
    CompressReads(PreparedErrorCorrection),
    Assemble(Vec<PathBuf>),
    GluePlasmids(PathBuf),
    CopyFiles(Vec<(PathBuf, PathBuf)>),
    Polish {
        corrected: PathBuf,
        assembled: PathBuf,
        contigs: bool,
        output_dir: PathBuf,
    },
    CheckRna(PathBuf),
    CheckAssembly {
        contigs: PathBuf,
        scaffolds: PathBuf,
        plasmid: bool,
    },
    BreakScaffolds {
        scaffolds: PathBuf,
        misc_dir: PathBuf,
    },
}

impl Action {
    fn run(&self, log: &mut dyn Write, in_process: bool) -> io::Result<()> {
        match self {
            Self::SplitInterlaced { args, destination } => {
                preprocess_interlaced_reads::main(args, destination, log)
            }
            Self::PreprocessContigs { args, destination } => preprocess_contigs::main(
                args,
                destination,
                THRESHOLD_FOR_BREAKING_ADDITIONAL_CONTIGS,
                log,
            ),
            Self::CorrectReads(prepared) => prepared.run_tool_with_limits(in_process),
            Self::CompressReads(prepared) => prepared.compress(log),
            Self::Assemble(paths) => {
                let iteration = IterationConfig::load(paths)?;
                let _limit = StageMemoryLimit::set(iteration.launch.max_memory, in_process)?;
                let (mut context, base, overlays) = iteration.create_context()?;
                assemble_genome(&mut context, &base, &overlays)
            }
            Self::GluePlasmids(latest) => plasmid_glue::main(latest),
            Self::CopyFiles(pairs) => copy_files::main(
                pairs
                    .iter()
                    .map(|(from, to)| (from.as_path(), to.as_path())),
            ),
            Self::Polish {
                corrected,
                assembled,
                contigs,
                output_dir,
            } => {
                let kind = if *contigs {
                    AssemblyType::Contigs
                } else {
                    AssemblyType::Scaffolds
                };
                correction_iteration_script::main(corrected, assembled, kind, output_dir, log)
            }
            Self::CheckRna(transcripts) => {
                check_test_script::main(TestMode::Rna { transcripts }, log)
            }
            Self::CheckAssembly {
                contigs,
                scaffolds,
                plasmid,
            } => check_test_script::main(
                TestMode::Assembly {
                    contigs,
                    scaffolds,
                    plasmid: *plasmid,
                },
                log,
            ),
            Self::BreakScaffolds {
                scaffolds,
                misc_dir,
            } => breaking_scaffolds_script::main(
                scaffolds,
                misc_dir,
                THRESHOLD_FOR_BREAKING_SCAFFOLDS,
            ),
        }
    }

    fn is_compute_stage(&self) -> bool {
        matches!(
            self,
            Self::Assemble(_) | Self::CorrectReads(_) | Self::Polish { .. }
        )
    }
}

#[derive(Default, Deserialize, Serialize)]
struct Manifest {
    assembly_tmp: Option<PathBuf>,
    actions: BTreeMap<String, Action>,
}

fn read_manifest(path: &Path) -> io::Result<Manifest> {
    serde_yaml::from_reader(BufReader::new(File::open(path)?))
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))
}

pub fn run_internal_stage(manifest: &Path, stage: &str, log: &mut dyn Write) -> io::Result<()> {
    let manifest = read_manifest(manifest)?;
    manifest
        .actions
        .get(stage)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unknown workflow stage {stage}"),
            )
        })?
        .run(log, false)
}

struct Plan<'a> {
    options: &'a WorkflowOptions,
    executable: String,
    commands: Vec<Command>,
    manifest: Manifest,
}

fn path_arg(path: &Path) -> io::Result<String> {
    path.to_str().map(str::to_owned).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a UTF-8 path", path.display()),
        )
    })
}

fn mpi_assembly_argv(
    runtime: &Runtime<'_>,
    paths: &[PathBuf],
) -> io::Result<(String, Vec<String>)> {
    let (path, mut args) = match runtime.mpi {
        Some(path) => (path.to_owned(), Vec::new()),
        None => (launcher_path(runtime), vec!["hpc".into()]),
    };
    for path in paths {
        args.push(path_arg(path)?);
    }
    Ok((path_arg(&path)?, args))
}

fn launcher_path(runtime: &Runtime<'_>) -> PathBuf {
    runtime.executable.map(Path::to_owned).unwrap_or_else(|| {
        runtime
            .binary_dir
            .join(format!("spades{}", std::env::consts::EXE_SUFFIX))
    })
}

impl<'a> Plan<'a> {
    fn new(options: &'a WorkflowOptions, runtime: &Runtime<'_>) -> io::Result<Self> {
        let executable = path_arg(runtime.executable.unwrap_or_else(|| Path::new("spades")))?;
        Ok(Self {
            options,
            executable,
            commands: Vec::new(),
            manifest: Manifest::default(),
        })
    }

    fn load(options: &'a WorkflowOptions, runtime: &Runtime<'_>) -> io::Result<Self> {
        let mut plan = Self::new(options, runtime)?;
        plan.commands = read_commands_from_yaml(&options.output_dir.join(COMMANDS_FILE))?;
        plan.manifest = read_manifest(&options.output_dir.join(ACTIONS_FILE))?;
        // A resumed workflow can be run from a new installation of the same version.
        for (number, command) in plan.commands.iter_mut().enumerate() {
            if command.short_name == before_start_stage::SHORT_NAME
                && options
                    .checkpoint_path(number, &command.short_name)
                    .is_file()
            {
                // Startup cleanup already ran. Some paths may now belong to this workflow.
                command.del_after.clear();
            }
            if command
                .args
                .first()
                .is_some_and(|arg| arg == "--internal-stage")
            {
                command.path = plan.executable.clone();
            } else if command.mpi_support
                && let Some(mpi) = runtime.mpi
            {
                command.path = path_arg(mpi)?;
            }
        }
        Ok(plan)
    }

    fn resume_iteration(&self, index: usize) -> io::Result<()> {
        let command = &self.commands[index];
        if matches!(command.short_name.parse(), Ok(StagePoint::Iteration { .. })) {
            let config = match self.manifest.actions.get(&command.short_name) {
                Some(Action::Assemble(paths)) => paths.first().map(PathBuf::as_path),
                None if command.mpi_support => command.args.first().map(Path::new),
                _ => None,
            };
            if let Some(config) = config {
                substitute_params(config, [("entry_point", "last".into())])?;
            }
        }
        Ok(())
    }

    fn marker(&mut self, stage: &str, id: &str) {
        self.commands
            .push(Command::new(stage, id, "true", Vec::new(), false));
    }

    fn add(&mut self, stage: &str, id: &str, action: Action) -> io::Result<&mut Command> {
        let args = vec![
            "--internal-stage".into(),
            path_arg(&self.options.output_dir.join(ACTIONS_FILE))?,
            id.into(),
        ];
        let mpi_support = matches!(&action, Action::Assemble(_))
            && self.options.execution.grid.engine() == GridEngine::SaveYaml;
        self.manifest.actions.insert(id.to_owned(), action);
        self.commands.push(Command::new(
            stage,
            id,
            self.executable.clone(),
            args,
            mpi_support,
        ));
        Ok(self.commands.last_mut().expect("command was added"))
    }

    fn add_assembly(
        &mut self,
        iteration: &super::spades_pipeline::stages::spades_stage::AssemblyIteration,
        paths: Vec<PathBuf>,
        runtime: &Runtime<'_>,
    ) -> io::Result<()> {
        let stage = format!("K{}", iteration.stage.k);
        let id = stage.to_ascii_lowercase();
        let config_dir = iteration
            .output_dir
            .strip_prefix(&self.options.output_dir)
            .unwrap_or(&iteration.output_dir)
            .to_owned();
        if matches!(
            self.options.execution.grid.engine(),
            GridEngine::Mpi | GridEngine::Slurm | GridEngine::SaveMpiSh
        ) {
            let (path, args) = mpi_assembly_argv(runtime, &paths)?;
            let mut command = Command::new(stage, id, path, args, true);
            command.config_dir = config_dir;
            self.commands.push(command);
        } else {
            self.add(&stage, &id, Action::Assemble(paths))?.config_dir = config_dir;
        }
        Ok(())
    }

    fn write(&self, runtime: &Runtime<'_>) -> io::Result<()> {
        let output = &self.options.output_dir;
        let mut temp = NamedTempFile::new_in(output)?;
        serde_yaml::to_writer(temp.as_file_mut(), &self.manifest).map_err(io::Error::other)?;
        temp.as_file_mut().flush()?;
        temp.persist(output.join(ACTIONS_FILE))
            .map_err(|error| error.error)?;
        let execution = &self.options.execution;
        let engine = execution.grid.engine();
        let mut mpi_primary;
        let primary = if engine == GridEngine::SaveYaml
            && execution.only_generate_config.unwrap_or_default()
        {
            // The upstream pre-execution dump selects the MPI assembly entry point.
            mpi_primary = self.commands.clone();
            for command in &mut mpi_primary {
                if let Some(Action::Assemble(paths)) =
                    self.manifest.actions.get(&command.short_name)
                {
                    (command.path, command.args) = mpi_assembly_argv(runtime, paths)?;
                }
            }
            &mpi_primary
        } else {
            &self.commands
        };
        write_commands_to_sh(primary, &output.join("run_spades.sh"))?;
        write_commands_to_yaml(primary, &output.join(COMMANDS_FILE))?;
        let cluster = output.join("run_spades_on_cluster.sh");
        match engine {
            GridEngine::Local => {}
            GridEngine::Mpi => {
                let executor = executor_mpi::Executor::new(self.options);
                let mut script = File::create(cluster)?;
                writeln!(script, "set -e")?;
                for command in &self.commands {
                    writeln!(script, "{}", shell_command(&executor.command_argv(command)))?;
                }
            }
            GridEngine::Slurm => executor_slurm::Executor::new(self.options)
                .dump_commands(&self.commands, &cluster)?,
            GridEngine::SaveYaml | GridEngine::SaveMpiSh => {
                write_commands_to_sh(&self.commands, &cluster)?;
            }
        }
        Ok(())
    }
}

fn input_libraries(options: &WorkflowOptions) -> io::Result<Vec<InputLibrary>> {
    let original = options.output_dir.join(ORIGINAL_DATASET);
    let mut libraries = if options.resume != ResumeMode::Fresh && original.is_file() {
        read_input_dataset(&original)?
    } else {
        match &options.input {
            InputData::Inline(libraries) => libraries.clone(),
            InputData::Yaml(path) => read_input_dataset(path)?,
            InputData::BundledTest { additional } => {
                materialize_bundled_test(options, additional.clone())?
            }
            InputData::Resume => {
                read_input_dataset(&options.output_dir.join("input_dataset.yaml"))?
            }
        }
    };
    relative2abs_paths(&mut libraries, Path::new("."))?;
    correct_dataset(&mut libraries);
    check_dataset_reads(&libraries, options)?;
    write_input_dataset(&original, &libraries)?;
    Ok(libraries)
}

fn add_preprocessing(plan: &mut Plan<'_>, libraries: &mut [InputLibrary]) -> io::Result<PathBuf> {
    let Some(preprocess) = PreprocessReadsStage::generate_config(plan.options, libraries)? else {
        let dataset = plan.options.output_dir.join("input_dataset.yaml");
        write_input_dataset(&dataset, libraries)?;
        return Ok(dataset);
    };
    let destination = plan.options.output_dir.join("split_input");
    let tmp = destination.join("tmp");
    for step in preprocess.steps() {
        let stage = step.name();
        let id = step.short_name();
        match step {
            PreprocessReadStep::Start | PreprocessReadStep::Finish => plan.marker(stage, id),
            PreprocessReadStep::Interlaced => {
                plan.add(
                    stage,
                    id,
                    Action::SplitInterlaced {
                        args: tmp.join("interlaced"),
                        destination: destination.clone(),
                    },
                )?;
            }
            PreprocessReadStep::AdditionalContigs => {
                plan.add(
                    stage,
                    id,
                    Action::PreprocessContigs {
                        args: tmp.join("contigs"),
                        destination: destination.clone(),
                    },
                )?;
            }
        }
    }
    Ok(preprocess.dataset_yaml().to_owned())
}

fn add_error_correction(
    plan: &mut Plan<'_>,
    dataset: &Path,
    libraries: &[InputLibrary],
) -> io::Result<Option<PathBuf>> {
    let Some(correction) = ErrorCorrectionPlan::new(
        plan.options,
        dataset,
        plan.options.execution.configs_dir.as_deref(),
        libraries,
    ) else {
        return Ok(None);
    };
    let reprepare = !correction.config_path().is_file()
        || matches!(
            plan.options.resume,
            ResumeMode::Fresh | ResumeMode::Restart(StagePoint::ErrorCorrection)
        );
    let prepared = if reprepare {
        correction.prepare()?
    } else {
        correction.resume()?
    };
    let corrected = prepared.corrected_dataset_yaml.clone();
    plan.marker("Read error correction", error_correction_stage::STAGE_START);
    let read = plan.add(
        "Error correction",
        error_correction_stage::RUN_TOOL,
        Action::CorrectReads(prepared.clone()),
    )?;
    read.config_dir = PathBuf::from("corrected/configs");
    read.output_files.push(corrected.clone());
    read.del_after.push(prepared.working_dir.clone());
    plan.add(
        "corrected reads compression",
        error_correction_stage::COMPRESS,
        Action::CompressReads(prepared),
    )?;
    plan.marker(
        "Read error correction",
        error_correction_stage::STAGE_FINISH,
    );
    Ok(Some(corrected))
}

fn add_assembly(
    plan: &mut Plan<'_>,
    runtime: &Runtime<'_>,
    input_dataset: &Path,
    corrected: Option<&Path>,
    libraries: &[InputLibrary],
    previous_tmp: Option<&Path>,
    log: &mut dyn Write,
) -> io::Result<SpadesStage> {
    let options = plan.options;
    let tmp_root = options.tmp_dir();
    let absolute_tmp_root = absolute(&tmp_root)?;
    let previous_tmp = previous_tmp.filter(|path| {
        path.parent()
            .is_some_and(|parent| absolute(parent).is_ok_and(|parent| parent == absolute_tmp_root))
    });
    let assembly_tmp = match previous_tmp {
        Some(path) => {
            fs::create_dir_all(path)?;
            path.to_owned()
        }
        None => {
            fs::create_dir_all(&tmp_root)?;
            tempfile::Builder::new()
                .prefix("spades_")
                .tempdir_in(tmp_root)?
                .keep()
        }
    };
    plan.manifest.assembly_tmp = Some(assembly_tmp.clone());
    let assembly = SpadesStage::new_with_log(
        options,
        libraries,
        input_dataset,
        corrected,
        &assembly_tmp,
        log,
    )?;
    if let ResumeMode::Restart(StagePoint::Iteration { k, .. }) = &options.resume
        && !assembly.used_k.contains(k)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("restart stage k{k} is not in this workflow"),
        ));
    }
    assembly.prepare()?;
    plan.marker("Assembling", "as_start");
    for iteration in &assembly.iterations {
        let entry_point = match &options.resume {
            ResumeMode::Restart(StagePoint::Iteration {
                k,
                substage: Some(substage),
            }) if *k == iteration.stage.k => substage.as_str(),
            _ => BASE_STAGE,
        };
        let configs = iteration.stage.generate_config(
            options,
            &assembly.dataset_info,
            &assembly_tmp,
            entry_point,
            runtime.hmm_paths,
            runtime.sewage_matrix,
        )?;
        plan.add_assembly(iteration, configs, runtime)?;
    }
    if assembly.plasmid_glue {
        plan.add(
            "metaextrachromosomal glue files",
            "plasmid_copy_files",
            Action::GluePlasmids(assembly.latest.clone()),
        )?;
    }
    let pairs = assembly
        .copy
        .output
        .iter()
        .map(|pair| (pair.tmp_file.clone(), pair.output_file.clone()))
        .collect();
    let command = plan.add("Copy files", "copy_files", Action::CopyFiles(pairs))?;
    command
        .del_after
        .extend(assembly.copy.del_after.iter().cloned());
    plan.marker("Assembling", "as_finish");
    Ok(assembly)
}

fn add_mismatch_correction(
    plan: &mut Plan<'_>,
    files: &SpadesOutputFiles,
    input_dataset: &Path,
    runtime: &Runtime<'_>,
) -> io::Result<()> {
    let options = plan.options;
    if options.correction.mismatch_correction.unwrap_or_default() {
        if runtime.bwa.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "external BWA paths are unsupported; select a bundled polishing aligner",
            ));
        }
        if let Some(correction) = CorrectionStage::new(
            options,
            files,
            input_dataset,
            options.execution.configs_dir.as_deref(),
        ) {
            plan.marker("Mismatch correction", correction_stage::STAGE_START);
            for (index, iteration) in correction.iterations.iter().enumerate() {
                let prepared =
                    if options.resume != ResumeMode::Fresh && iteration.config_path().is_file() {
                        iteration.resume()?
                    } else {
                        iteration.prepare()?
                    };
                let name = if index == 0 {
                    "Mismatch correction contigs"
                } else {
                    "Mismatch correction scaffolds"
                };
                let command = plan.add(
                    name,
                    prepared.short_name,
                    Action::Polish {
                        corrected: prepared.corrected.clone(),
                        assembled: prepared.assembled.clone(),
                        contigs: index == 0,
                        output_dir: prepared.output_dir.clone(),
                    },
                )?;
                command.config_dir = prepared
                    .config_path
                    .parent()
                    .unwrap_or(&prepared.corrector_output_dir)
                    .to_owned();
                command.del_after.extend(prepared.cleanup_paths());
            }
            plan.marker("Mismatch correction", correction_stage::STAGE_FINISH);
        }
    }
    Ok(())
}

fn prepare<'a>(
    options: &'a WorkflowOptions,
    runtime: &Runtime<'_>,
    previous_tmp: Option<&Path>,
    log: &mut dyn Write,
) -> io::Result<Plan<'a>> {
    fs::create_dir_all(&options.output_dir)?;
    let libraries = input_libraries(options)?;
    let mut prepared_libraries = libraries.clone();
    let mut plan = Plan::new(options, runtime)?;
    let previous_plan = options.output_dir.join(COMMANDS_FILE);
    // Resumed stages may still need files listed for cleanup by a later command.
    let stale_plan = (options.resume == ResumeMode::Fresh).then_some(previous_plan.as_path());
    plan.commands
        .push(before_start_stage::get_command(stale_plan)?);
    let dataset = add_preprocessing(&mut plan, &mut prepared_libraries)?;
    let corrected = add_error_correction(&mut plan, &dataset, &prepared_libraries)?;
    let files = if options.stages.assemble() {
        let assembly = add_assembly(
            &mut plan,
            runtime,
            &dataset,
            corrected.as_deref(),
            &libraries,
            previous_tmp,
            log,
        )?;
        add_mismatch_correction(&mut plan, &assembly.output_files, &dataset, runtime)?;
        assembly.output_files
    } else {
        SpadesOutputFiles::new(options)
    };
    if options.test_mode {
        let action = if options.mode.is_rna() {
            Action::CheckRna(files.result_transcripts)
        } else {
            Action::CheckAssembly {
                contigs: files.result_contigs,
                scaffolds: files.result_scaffolds.clone(),
                plasmid: options.mode.is_plasmid(),
            }
        };
        plan.add("Check test", "check_test", action)?;
    }
    plan.add(
        "Breaking scaffolds",
        "bs",
        Action::BreakScaffolds {
            scaffolds: files.result_scaffolds,
            misc_dir: files.misc_dir,
        },
    )?;
    plan.marker("Terminate", "terminate");
    Ok(plan)
}

fn restart_index(commands: &[Command], point: &StagePoint) -> Option<usize> {
    let short = point.short_name();
    commands.iter().position(|command| {
        command.short_name == short
            || command.short_name.strip_suffix("_start") == Some(short.as_str())
            || (*point == StagePoint::TerminatePipeline && command.short_name == "terminate")
    })
}

fn discard_checkpoints(
    options: &WorkflowOptions,
    commands: &[Command],
    start: usize,
) -> io::Result<()> {
    for (number, command) in commands.iter().enumerate().skip(start) {
        let checkpoint = options.checkpoint_path(number, &command.short_name);
        match fs::remove_file(checkpoint) {
            Ok(()) => (),
            Err(error) if error.kind() == io::ErrorKind::NotFound => (),
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

fn report_output(log: &mut dyn Write, prefix: &str, path: &Path) -> io::Result<()> {
    if path.is_file() {
        writeln!(log, " * {prefix} {}", path.display())?;
    }
    Ok(())
}

fn print_info_about_output_files(options: &WorkflowOptions, log: &mut dyn Write) -> io::Result<()> {
    writeln!(log)?;
    let corrected = options.output_dir.join("corrected/corrected.yaml");
    if options.stages.correct_reads() && corrected.is_file() {
        writeln!(
            log,
            " * Corrected reads are in {}/corrected/",
            options.output_dir.display()
        )?;
    }
    if !options.stages.assemble() {
        return Ok(());
    }
    let files = SpadesOutputFiles::new(options);
    if options.mode.is_rna() {
        report_output(
            log,
            "Assembled transcripts are in",
            &files.result_transcripts,
        )?;
        report_output(
            log,
            "Transcript paths are in",
            &files.result_transcripts_paths,
        )?;
        for filter in ["hard", "soft"] {
            let path = options
                .output_dir
                .join(format!("{filter}_filtered_transcripts.fasta"));
            report_output(log, &format!("{filter} filtered transcripts are in"), &path)?;
        }
    } else {
        report_output(log, "Assembled contigs are in", &files.result_contigs)?;
        report_output(log, "Contig paths are in", &files.result_contigs_paths)?;
        report_output(log, "Assembled scaffolds are in", &files.result_scaffolds)?;
        report_output(log, "Scaffold paths are in", &files.result_scaffolds_paths)?;
        if options.mode.is_plasmid() && !files.result_contigs.is_file() {
            let message = if options.mode.is_meta() {
                "No complete extrachromosomal contigs assembled"
            } else {
                "No plasmid contigs assembled"
            };
            writeln!(log, "{message}")?;
        }
    }
    if options.hmm_mode() {
        report_output(log, "Domain graph is in", &files.result_domain_graph)?;
        report_output(
            log,
            "Gene cluster sequences are in",
            &files.result_gene_clusters,
        )?;
        report_output(log, "BGC statistics are in", &files.result_bgc_statistics)?;
    }
    report_output(log, "Assembly graph is in", &files.result_graph)?;
    report_output(
        log,
        "Assembly graph in GFA format is in",
        &files.result_graph_gfa,
    )?;
    if options.mode.is_sewage() {
        report_output(
            log,
            "Lineage abundances are in",
            &files.result_sewage_lineages,
        )?;
    }
    Ok(())
}

pub fn print_citation(mode: WorkflowMode, log: &mut dyn Write) -> io::Result<()> {
    let (name, doi) = match mode {
        WorkflowMode::Plasmid => ("plasmidSPAdes", "10.1093/bioinformatics/btw493"),
        WorkflowMode::Biosynthetic => ("BiosyntheticSPAdes", "10.1101/gr.243477.118"),
        WorkflowMode::Meta => ("metaSPAdes", "10.1101/gr.213959.116"),
        WorkflowMode::MetaPlasmid => ("metaplasmidSPAdes", "10.1101/gr.241299.118"),
        WorkflowMode::MetaViral => ("metaviralSPAdes", "10.1093/bioinformatics/btaa490"),
        WorkflowMode::Corona | WorkflowMode::CoronaSewage => {
            ("coronaSPAdes", "10.1093/bioinformatics/btab597")
        }
        WorkflowMode::RnaViral => ("rnaviralSPAdes", "10.21203/rs.3.rs-1827448/v1"),
        WorkflowMode::Rna => ("rnaSPAdes", "10.1093/gigascience/giz100"),
        _ => ("SPAdes", "10.1002/cpbi.102"),
    };
    writeln!(
        log,
        "\nThank you for using {name}! If you use it in your research, please cite:"
    )?;
    writeln!(log, "  https://doi.org/{doi}")
}

pub fn write_params(output: &Path, argv: &[String]) -> io::Result<()> {
    let mut file = NamedTempFile::new_in(output)?;
    if argv.iter().any(|arg| arg.contains(['\n', '\r', '\t'])) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "a SPAdes argument contains a tab or newline",
        ));
    }
    writeln!(file, "Command line: {}\t", argv.join("\t"))?;
    writeln!(
        file,
        "\nSystem information:\n  SPAdes version: {}",
        VERSION.trim()
    )?;
    writeln!(file, "\nOutput dir: {}", output.display())?;
    file.flush()?;
    file.persist(output.join("params.txt"))
        .map_err(|error| error.error)?;
    Ok(())
}

pub fn run(
    options: &WorkflowOptions,
    runtime: &Runtime<'_>,
    log: &mut dyn Write,
) -> io::Result<WorkflowOutcome> {
    run_workflow(options, runtime, log, true)
}

/// Run workflow stages and leave the final banner to the caller's log handling.
pub fn run_without_finish_banner(
    options: &WorkflowOptions,
    runtime: &Runtime<'_>,
    log: &mut dyn Write,
) -> io::Result<WorkflowOutcome> {
    run_workflow(options, runtime, log, false)
}

fn run_workflow(
    options: &WorkflowOptions,
    runtime: &Runtime<'_>,
    log: &mut dyn Write,
    finish_banner: bool,
) -> io::Result<WorkflowOutcome> {
    let options = normalize_workflow_options(options)?;
    let options = &options;
    let plan = match &options.resume {
        ResumeMode::Fresh => {
            let plan = prepare(options, runtime, None, log)?;
            discard_checkpoints(options, &plan.commands, 0)?;
            plan.write(runtime)?;
            plan
        }
        ResumeMode::Continue if options.output_dir.join(ACTIONS_FILE).is_file() => {
            let plan = Plan::load(options, runtime)?;
            if let Some((index, _)) = first_incomplete_command(options, &plan.commands) {
                plan.resume_iteration(index)?;
            }
            plan
        }
        ResumeMode::Continue => {
            let plan = prepare(options, runtime, None, log)?;
            if let Some((index, _)) = first_incomplete_command(options, &plan.commands) {
                plan.resume_iteration(index)?;
            }
            plan.write(runtime)?;
            plan
        }
        ResumeMode::Restart(point) => {
            let previous_commands =
                read_commands_from_yaml(&options.output_dir.join(COMMANDS_FILE))?;
            let previous = match read_manifest(&options.output_dir.join(ACTIONS_FILE)) {
                Ok(manifest) => Some(manifest),
                Err(error) if error.kind() == io::ErrorKind::NotFound => None,
                Err(error) => return Err(error),
            };
            let plan = prepare(
                options,
                runtime,
                previous
                    .as_ref()
                    .and_then(|state| state.assembly_tmp.as_deref()),
                log,
            )?;
            let start = if *point == StagePoint::Last {
                if let Some((_, command)) = first_incomplete_command(options, &previous_commands) {
                    plan.commands
                        .iter()
                        .position(|next| next.short_name == command.short_name)
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!(
                                    "incomplete stage {} is not in this workflow",
                                    command.short_name
                                ),
                            )
                        })?
                } else {
                    plan.commands.len().saturating_sub(1)
                }
            } else {
                restart_index(&plan.commands, point).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("restart stage {point} is not in this workflow"),
                    )
                })?
            };
            if start > 0 {
                let preceding = &plan.commands[start - 1];
                if previous_commands
                    .get(start - 1)
                    .map(|command| &command.short_name)
                    != Some(&preceding.short_name)
                    || !options
                        .checkpoint_path(start - 1, &preceding.short_name)
                        .is_file()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "cannot restart at {point}: previous stage {} is incomplete or changed",
                            preceding.short_name
                        ),
                    ));
                }
            }
            if *point == StagePoint::Last {
                plan.resume_iteration(start)?;
            }
            discard_checkpoints(options, &previous_commands, start)?;
            discard_checkpoints(options, &plan.commands, start)?;
            plan.write(runtime)?;
            plan
        }
    };

    if let Some(argv) = runtime.argv {
        write_params(&options.output_dir, argv)?;
    }
    let engine = options.execution.grid.engine();
    if options.execution.only_generate_config.unwrap_or_default()
        || matches!(engine, GridEngine::SaveYaml | GridEngine::SaveMpiSh)
    {
        return Ok(WorkflowOutcome::Configured);
    }
    let dispatch = |command: &Command, log: &mut dyn Write| {
        let Some(action) = plan.manifest.actions.get(&command.short_name) else {
            return Ok(CommandDispatch::External);
        };
        let compute_stage = action.is_compute_stage();
        if engine != GridEngine::Local && runtime.executable.is_some() && compute_stage {
            return Ok(CommandDispatch::External);
        }
        let result = if engine == GridEngine::Local && compute_stage {
            workflow::run_stage(log, |log| {
                let _files = PreserveFileLimit::new();
                action.run(log, true)
            })
        } else {
            action.run(log, false)
        };
        result.map_err(|error| {
            if matches!(
                action,
                Action::CompressReads(_)
                    | Action::GluePlasmids(_)
                    | Action::CopyFiles(_)
                    | Action::CheckRna(_)
                    | Action::CheckAssembly { .. }
                    | Action::BreakScaffolds { .. }
            ) {
                StageOutputFailure::wrap(error)
            } else {
                error
            }
        })?;
        Ok(CommandDispatch::Handled)
    };
    let outcome = match engine {
        GridEngine::Local => {
            executor_local::Executor::new(options).execute(&plan.commands, log, dispatch)?
        }
        GridEngine::Mpi => {
            executor_mpi::Executor::new(options).execute(&plan.commands, log, dispatch)?
        }
        GridEngine::Slurm => {
            let executor = executor_slurm::Executor::new(options);
            let submission = executor.submit(&plan.commands, log)?;
            if let Some(job) = submission.last_job() {
                if options.execution.grid.wait.unwrap_or_default() {
                    executor.join(job, log)?;
                    if submission.stopped_after.is_none() {
                        print_info_about_output_files(options, log)?;
                    }
                } else {
                    writeln!(log, "Last job name: {job}")?;
                }
            }
            return Ok(WorkflowOutcome::Submitted(submission));
        }
        GridEngine::SaveYaml | GridEngine::SaveMpiSh => {
            unreachable!("command export finished above")
        }
    };
    if outcome == ExecutionOutcome::Complete {
        print_info_about_output_files(options, log)?;
        if finish_banner {
            writeln!(log, "\n======= SPAdes pipeline finished.")?;
        }
    }
    Ok(WorkflowOutcome::Executed(outcome))
}

fn normalize_workflow_options(options: &WorkflowOptions) -> io::Result<WorkflowOptions> {
    let mut options = options.clone();
    let absolute = |path: &mut PathBuf| -> io::Result<()> {
        if path.as_os_str().is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a workflow path is empty",
            ));
        }
        *path = absolute_input_path(path, Path::new("."))?;
        Ok(())
    };
    // Generated paths are interpreted by both the launcher's working directory and INFO readers.
    absolute(&mut options.output_dir)?;
    for path in [
        &mut options.tmp_dir,
        &mut options.execution.configs_dir,
        &mut options.assembly.reference,
        &mut options.assembly.series_analysis,
        &mut options.assembly.custom_hmms,
    ]
    .into_iter()
    .flatten()
    {
        absolute(path)?;
    }
    if let InputData::Yaml(path) = &mut options.input {
        absolute(path)?;
    }
    // On a restart, an explicit mismatch correction setting overrides an older careful setting.
    options.correction.mismatch_correction = options
        .correction
        .mismatch_correction
        .or(options.correction.careful);
    Ok(options)
}
