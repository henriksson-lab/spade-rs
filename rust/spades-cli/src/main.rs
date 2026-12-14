// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    env,
    ffi::OsString,
    fs::{self, File, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

use spades_core::{
    common::utils::logger::{error_codes::ErrorCodes, workflow::StagePanicked},
    projects::spades::pipeline::{
        spades::{self, Runtime, WorkflowOutcome},
        spades_pipeline::{
            executors::executor_base::{ExecutionOutcome, ProcessFailure, StageOutputFailure},
            options_storage::{GridEngine, ResumeMode},
            resources::RuntimeResources,
        },
    },
};

mod workflow_warnings;

struct Log {
    terminal: io::Stdout,
    file: File,
}

impl Write for Log {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.terminal.write_all(data)?;
        self.file.write_all(data)?;
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.terminal.flush()?;
        self.file.flush()
    }
}

fn internal_stage(args: &[OsString]) -> io::Result<()> {
    let [_, _, manifest, stage] = args else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected a workflow manifest and stage name",
        ));
    };
    let stage = stage.to_str().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "workflow stage name must be UTF-8",
        )
    })?;
    spades::run_internal_stage(Path::new(manifest), stage, &mut io::stdout())
}

fn run(invocation: spades_cli::ResolvedInvocation) -> io::Result<()> {
    let options = invocation.options;
    if let Some(aligner) = options.assembly.graph_aligner
        && !options.execution.only_generate_config.unwrap_or_default()
    {
        aligner.ensure_available()?;
    }
    if let Some(aligner) = options.correction.polishing_aligner
        && let Some(feature) = aligner.missing_feature()
        && !options.execution.only_generate_config.unwrap_or_default()
    {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!(
                "the {} polishing aligner requires the {feature} feature",
                aligner.as_str()
            ),
        ));
    }
    let executable = env::current_exe()?;
    let executable_dir = executable.parent().unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(&options.output_dir)?;
    let assets_override = env::var_os("SPADES_RESOURCE_DIR").map(PathBuf::from);
    let resources =
        RuntimeResources::resolve(&options, assets_override.as_deref(), executable_dir)?;
    if matches!(
        options.execution.grid.engine(),
        GridEngine::Mpi | GridEngine::Slurm
    ) && options.stages.assemble()
        && !options.execution.only_generate_config.unwrap_or_default()
    {
        if !cfg!(feature = "mpi") {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "this SPAdes build requires the mpi feature for distributed assembly",
            ));
        }
    }
    let resume = options.resume != ResumeMode::Fresh;
    let log_file = options.output_dir.join("spades.log");
    if !resume {
        File::create(&log_file)?;
    }
    let file = OpenOptions::new()
        .create(true)
        .append(true)
        .open(&log_file)?;
    let mut log = Log {
        terminal: io::stdout(),
        file,
    };
    writeln!(log, "SPAdes version: {}", spades::VERSION.trim())?;
    writeln!(log, "Output dir: {}", options.output_dir.display())?;
    let runtime = Runtime {
        executable: Some(&executable),
        binary_dir: &resources.binary_dir,
        hmm_paths: &resources.hmm_paths,
        sewage_matrix: resources.sewage_matrix.as_deref(),
        bwa: None,
        mpi: None,
        argv: Some(&invocation.normalized_argv),
    };
    match spades::run_without_finish_banner(&options, &runtime, &mut log) {
        Ok(WorkflowOutcome::Configured) => {
            if !workflow_warnings::log_warnings(&log_file, &mut log, false)? {
                writeln!(log, "\n======= SPAdes pipeline submitted.")?;
            }
            writeln!(
                log,
                "\nSPAdes commands were written to {}.",
                options.output_dir.display()
            )?;
            log.flush()
        }
        Ok(outcome) => {
            let with_warnings = workflow_warnings::log_warnings(&log_file, &mut log, false)?;
            let complete = match outcome {
                WorkflowOutcome::Executed(ExecutionOutcome::Complete) => true,
                WorkflowOutcome::Submitted(submission) => {
                    options.execution.grid.wait.unwrap_or_default()
                        && submission.stopped_after.is_none()
                        && submission.last_job().is_some()
                }
                _ => false,
            };
            if !with_warnings {
                if complete {
                    writeln!(log, "\n======= SPAdes pipeline finished.")?;
                } else if options.execution.grid.engine() == GridEngine::Slurm
                    && !options.execution.grid.wait.unwrap_or_default()
                {
                    writeln!(log, "\n======= SPAdes pipeline submitted.")?;
                }
            }
            writeln!(
                log,
                "\nSPAdes log can be found here: {}",
                log_file.display()
            )?;
            spades::print_citation(options.mode, &mut log)?;
            log.flush()
        }
        Err(error) => {
            let _ = writeln!(log.file, "\n== Error ==  {error}");
            let _ = workflow_warnings::log_warnings(&log_file, &mut log, true);
            Err(error)
        }
    }
}

fn exit_on_error(error: io::Error) -> ExitCode {
    eprintln!("\n== Error ==  {error}");
    let cause = error.get_ref();
    if cause.is_some_and(|error| error.is::<StagePanicked>()) {
        return ExitCode::from(StagePanicked::EXIT_CODE);
    }
    if cause.is_some_and(|error| error.is::<StageOutputFailure>()) {
        return ExitCode::from(ErrorCodes::GeneralError as u8);
    }
    if let Some(status) = cause
        .and_then(|error| error.downcast_ref::<ProcessFailure>())
        .and_then(|error| error.status.code())
        .and_then(|status| u8::try_from(status).ok())
    {
        return ExitCode::from(status);
    }
    let code = match error.kind() {
        io::ErrorKind::InvalidInput => ErrorCodes::InvalidParameter,
        io::ErrorKind::NotFound => ErrorCodes::InputFileNotFound,
        io::ErrorKind::InvalidData => ErrorCodes::InvalidInputFormat,
        io::ErrorKind::OutOfMemory => ErrorCodes::MemoryLimitExceeded,
        _ => ErrorCodes::IoError,
    };
    ExitCode::from(code as u8)
}

fn main() -> ExitCode {
    let mut args: Vec<OsString> = env::args_os().collect();
    if args
        .get(1)
        .is_some_and(|argument| argument == "--internal-stage")
    {
        return internal_stage(&args).map_or_else(exit_on_error, |()| ExitCode::SUCCESS);
    }
    if let Some(dispatch) = args
        .get(1)
        .and_then(|name| spades_cli::tools::resolve(name))
    {
        args.drain(..2);
        return dispatch(args.into_iter());
    }
    if let [_, help, tool] = args.as_slice()
        && help == "help"
        && let Some(dispatch) = spades_cli::tools::resolve(tool)
    {
        return dispatch(vec!["--help".into()].into_iter());
    }
    let invocation = match spades_cli::resolve_from_with_status(args) {
        Ok(invocation) => invocation,
        Err(error) => {
            let _ = error.print();
            return ExitCode::from(error.exit_code());
        }
    };
    run(invocation).map_or_else(exit_on_error, |()| ExitCode::SUCCESS)
}
