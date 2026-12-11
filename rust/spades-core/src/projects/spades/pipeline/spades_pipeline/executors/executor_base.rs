// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fmt,
    fs::{self, OpenOptions},
    io::{self, Write},
    path::{Component, Path, PathBuf},
    process::{self, ExitStatus, Stdio},
};

use super::super::{
    commands_parser::Command,
    options_storage::{ResumeMode, WorkflowOptions},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CommandDispatch {
    Handled,
    External,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ExecutionOutcome {
    Complete,
    StoppedAfter(String),
}

#[derive(Debug)]
pub struct ProcessFailure {
    pub program: String,
    pub status: ExitStatus,
}

impl fmt::Display for ProcessFailure {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{} failed with {}", self.program, self.status)
    }
}

impl std::error::Error for ProcessFailure {}

/// A workflow helper failed while producing or checking generated outputs.
#[derive(Debug)]
pub struct StageOutputFailure(io::Error);

impl StageOutputFailure {
    pub(crate) fn wrap(error: io::Error) -> io::Error {
        io::Error::new(error.kind(), Self(error))
    }
}

impl fmt::Display for StageOutputFailure {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, out)
    }
}

impl std::error::Error for StageOutputFailure {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.0)
    }
}

pub fn first_incomplete_command<'a>(
    options: &WorkflowOptions,
    commands: &'a [Command],
) -> Option<(usize, &'a Command)> {
    commands
        .iter()
        .enumerate()
        .find(|(num, command)| !options.checkpoint_path(*num, &command.short_name).is_file())
}

pub(super) fn should_skip(options: &WorkflowOptions, number: usize, command: &Command) -> bool {
    options.resume != ResumeMode::Fresh
        && !command.short_name.contains("_start")
        && !command.short_name.contains("_finish")
        && options
            .checkpoint_path(number, &command.short_name)
            .is_file()
}

pub(super) fn should_stop(stop_after: &str, command: &Command) -> bool {
    stop_after == command.short_name
        || (command.short_name.contains("_finish")
            && command.short_name.split('_').next() == Some(stop_after))
}

pub fn complete_stage(
    options: &WorkflowOptions,
    command: &Command,
    number: usize,
) -> io::Result<()> {
    rm_files(options, command)?;
    check_output(command)?;
    touch_file(&options.checkpoint_path(number, &command.short_name))
}

pub(super) fn execute(
    options: &WorkflowOptions,
    commands: &[Command],
    log: &mut dyn Write,
    mut run: impl FnMut(&Command, &mut dyn Write) -> io::Result<()>,
) -> io::Result<ExecutionOutcome> {
    let stop_after = options.stop_after.as_ref().map(ToString::to_string);
    for (number, command) in commands.iter().enumerate() {
        let checkpoint = options.checkpoint_path(number, &command.short_name);
        let is_start = command.short_name.contains("_start");
        let is_finish = command.short_name.contains("_finish");
        if should_skip(options, number, command) {
            writeln!(log, "===== Skipping {} (already processed)", command.stage)?;
            continue;
        }

        if !is_finish {
            writeln!(log, "\n===== {} started.\n", command.stage)?;
        }
        if !command.is_noop() {
            run(command, log)?;
        }

        rm_files(options, command)?;
        check_output(command).map_err(StageOutputFailure::wrap)?;
        if !is_start {
            writeln!(log, "\n===== {} finished.\n", command.stage)?;
        }
        touch_file(&checkpoint)?;

        if let Some(target) = &stop_after
            && should_stop(target, command)
        {
            writeln!(
                log,
                "\n======= Skipping the rest of SPAdes pipeline (--stop-after was set to '{target}'). You can continue later with --continue or --restart-from options\n"
            )?;
            log.flush()?;
            return Ok(ExecutionOutcome::StoppedAfter(target.clone()));
        }
    }
    log.flush()?;
    Ok(ExecutionOutcome::Complete)
}

pub(super) struct CleanupPlan {
    pub(super) roots: [PathBuf; 2],
    pub(super) targets: Vec<PathBuf>,
}

// Stages can name files that have yet to be created. Resolve existing
// ancestors and reject dangling links before appending missing components.
fn resolve_existing_ancestors(path: &Path) -> io::Result<PathBuf> {
    let mut existing = path;
    let mut missing = Vec::new();
    loop {
        match fs::canonicalize(existing) {
            Ok(mut resolved) => {
                resolved.extend(missing.into_iter().rev());
                return Ok(resolved);
            }
            Err(error) if error.kind() == io::ErrorKind::NotFound => {
                match fs::symlink_metadata(existing) {
                    Err(metadata_error) if metadata_error.kind() == io::ErrorKind::NotFound => {}
                    Ok(_) => return Err(error),
                    Err(metadata_error) => return Err(metadata_error),
                }
                let name = existing.file_name().ok_or(error)?;
                missing.push(name);
                existing = existing
                    .parent()
                    .filter(|parent| !parent.as_os_str().is_empty())
                    .unwrap_or_else(|| Path::new("."));
            }
            Err(error) => return Err(error),
        }
    }
}

fn invalid_cleanup_path(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        format!(
            "cleanup path {} must be below the output or temporary directory",
            path.display()
        ),
    )
}

fn within_cleanup_roots(path: &Path, roots: &[PathBuf; 2]) -> bool {
    !roots.iter().any(|root| path == root.as_path())
        && roots.iter().any(|root| path.starts_with(root))
}

pub(super) fn cleanup_plan(
    options: &WorkflowOptions,
    command: &Command,
) -> io::Result<Option<CleanupPlan>> {
    if command.del_after.is_empty() || options.execution.no_clear_after.unwrap_or_default() {
        return Ok(None);
    }

    let roots = [
        resolve_existing_ancestors(&options.output_dir)?,
        resolve_existing_ancestors(&options.tmp_dir())?,
    ];
    let mut targets = Vec::with_capacity(command.del_after.len());
    for path in &command.del_after {
        if path
            .components()
            .any(|part| matches!(part, Component::ParentDir))
        {
            return Err(invalid_cleanup_path(path));
        }
        let target = options.output_dir.join(path);
        let parent = target
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let basename = target
            .file_name()
            .ok_or_else(|| invalid_cleanup_path(&target))?;
        let entry = resolve_existing_ancestors(parent)?.join(basename);
        let resolved = resolve_existing_ancestors(&entry)?;
        if !within_cleanup_roots(&entry, &roots) || !within_cleanup_roots(&resolved, &roots) {
            return Err(invalid_cleanup_path(&target));
        }
        // Keep the final directory entry. Removing a safe symlink should
        // unlink it rather than remove the file it points to.
        targets.push(entry);
    }
    Ok(Some(CleanupPlan { roots, targets }))
}

pub fn rm_files(options: &WorkflowOptions, command: &Command) -> io::Result<()> {
    let Some(plan) = cleanup_plan(options, command)? else {
        return Ok(());
    };

    for path in plan.targets {
        let result = match fs::symlink_metadata(&path) {
            Ok(metadata) if metadata.is_dir() => fs::remove_dir_all(&path),
            Ok(metadata) if metadata.is_file() || metadata.file_type().is_symlink() => {
                fs::remove_file(&path)
            }
            Ok(_) => continue,
            Err(error) if error.kind() == io::ErrorKind::NotFound => continue,
            Err(error) => return Err(error),
        };
        match result {
            Ok(()) => {}
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

pub fn check_output(command: &Command) -> io::Result<()> {
    for output in &command.output_files {
        if !output.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "{} finished abnormally. {} was not found",
                    command.stage,
                    output.display()
                ),
            ));
        }
    }
    Ok(())
}

fn touch_file(checkpoint: &Path) -> io::Result<()> {
    if let Some(directory) = checkpoint.parent() {
        fs::create_dir_all(directory)?;
    }
    OpenOptions::new()
        .create(true)
        .append(true)
        .open(checkpoint)?;
    Ok(())
}

pub(super) fn run_process(words: &[String], log: &mut dyn Write) -> io::Result<()> {
    let (program, args) = words.split_first().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "a SPAdes command needs a program",
        )
    })?;
    let (mut output, writer) = io::pipe()?;
    let mut child = process::Command::new(program)
        .args(args)
        .stdout(Stdio::from(writer.try_clone()?))
        .stderr(Stdio::from(writer))
        .spawn()?;

    if let Err(error) = io::copy(&mut output, log) {
        let _ = child.kill();
        let _ = child.wait();
        return Err(error);
    }
    let status = child.wait()?;
    if !status.success() {
        return Err(io::Error::other(ProcessFailure {
            program: program.clone(),
            status,
        }));
    }
    Ok(())
}
