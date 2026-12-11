// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fmt,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    process,
    str::FromStr,
};

use super::super::{
    commands_parser::{Command, shell_command, shell_quote},
    options_storage::WorkflowOptions,
};
use super::executor_base::{self, ProcessFailure, cleanup_plan, should_skip, should_stop};

const SUBMISSION_FUNCTION: &str = r#"
job_id=
cluster=
submit_job() {
    if [ -n "$job_id" ]; then
        set -- "$@" --dependency "afterok:$job_id"
    fi
    if [ -n "$cluster" ]; then
        set -- "$@" --clusters "$cluster"
    fi
    reply=$("$@")
    reply=${reply#'Submitted batch job '}
    job_id=${reply%%;*}
    case "$job_id" in
        ''|0|*[!0-9]*) printf '%s\n' "Invalid Slurm job ID: $reply" >&2; exit 1 ;;
    esac
    case "$reply" in
        *';'*)
            cluster=${reply#*;}
            case "$cluster" in
                ''|*[!A-Za-z0-9_.-]*)
                    printf '%s\n' "Invalid Slurm cluster name: $reply" >&2
                    exit 1
                    ;;
            esac
            ;;
        *) cluster= ;;
    esac
    printf '%s\n' "Submitted batch job $job_id"
}
"#;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct JobId {
    pub id: u64,
    pub cluster: Option<String>,
}

impl FromStr for JobId {
    type Err = io::Error;

    fn from_str(reply: &str) -> io::Result<Self> {
        let reply = reply.trim();
        let reply = reply.strip_prefix("Submitted batch job ").unwrap_or(reply);
        let (id, cluster) = reply
            .split_once(';')
            .map_or((reply, None), |(id, cluster)| (id, Some(cluster)));
        let malformed = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid Slurm job ID: {reply:?}"),
            )
        };
        let id = id
            .bytes()
            .all(|byte| byte.is_ascii_digit())
            .then(|| id.parse::<u64>().ok())
            .flatten()
            .filter(|&value| value != 0)
            .ok_or_else(malformed)?;
        if cluster.is_some_and(|name| {
            name.is_empty()
                || !name
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || b"_.-".contains(&byte))
        }) {
            return Err(malformed());
        }
        Ok(Self {
            id,
            cluster: cluster.map(str::to_owned),
        })
    }
}

impl fmt::Display for JobId {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{}", self.id)?;
        if let Some(cluster) = &self.cluster {
            write!(out, ";{cluster}")?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Submission {
    pub jobs: Vec<JobId>,
    pub stopped_after: Option<String>,
}

impl Submission {
    pub fn last_job(&self) -> Option<&JobId> {
        self.jobs.last()
    }
}

type CheckpointRunner<'a> = dyn Fn(usize, &Command) -> io::Result<Vec<String>> + 'a;

pub struct Executor<'a> {
    options: &'a WorkflowOptions,
    checkpoint_runner: Option<&'a CheckpointRunner<'a>>,
}

struct SubmissionPlan {
    argv: Vec<Vec<String>>,
    stopped_after: Option<String>,
}

impl<'a> Executor<'a> {
    pub fn new(options: &'a WorkflowOptions) -> Self {
        Self {
            options,
            checkpoint_runner: None,
        }
    }

    /// The returned command runs cleanup and output checks in the workflow
    /// launcher, then creates the numbered checkpoint for the completed stage.
    pub fn with_checkpoint_runner(mut self, runner: &'a CheckpointRunner<'a>) -> Self {
        self.checkpoint_runner = Some(runner);
        self
    }

    fn scheduler_args(&self) -> io::Result<Vec<String>> {
        let execution = &self.options.execution;
        let memory_mb = execution.memory_gib().checked_mul(1024).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "Slurm memory is out of range")
        })?;
        let mut words = vec![
            "sbatch".into(),
            "--parsable".into(),
            "--hint=compute_bound".into(),
            "--mem-bind=verbose,none".into(),
            "--cpus-per-task".into(),
            execution.threads().to_string(),
            "--open-mode=append".into(),
            "--kill-on-invalid-dep=yes".into(),
            "--mem".into(),
            format!("{memory_mb}M"),
            "--time".into(),
            execution.grid.time().to_owned(),
            "--partition".into(),
            execution.grid.queue().to_owned(),
        ];
        words.extend(shlex::split(execution.grid.extra()).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid quoting in --grid-extra",
            )
        })?);
        Ok(words)
    }

    fn add_logs(&self, words: &mut Vec<String>) -> io::Result<()> {
        let path = self.options.output_dir.join("spades.log");
        let path = path_string(&path)?;
        words.extend(["-o".to_owned(), path.clone(), "-e".to_owned(), path]);
        Ok(())
    }

    fn wrapped_command(&self, command: &Command) -> io::Result<String> {
        if !command.mpi_support {
            return Ok(command.sh_str());
        }
        let execution = &self.options.execution;
        let mut words = vec![
            "srun".into(),
            "--cpus-per-task".into(),
            execution.threads().to_string(),
        ];
        if execution.grid.profile.unwrap_or_default() {
            let filename = format!(
                "{}_{}_{}.prof",
                command.stage, command.short_name, command.job_uuid
            );
            let path = path_string(&self.options.output_dir.join(filename))?;
            words.extend([
                "env".into(),
                format!("CPUPROFILE={path}"),
                "ompi_profile_helper.sh".into(),
            ]);
        }
        if execution.grid.valgrind.unwrap_or_default() {
            words.extend(["valgrind".into(), "--track-origins=yes".into()]);
        }
        words.extend(command.to_mpi_list());
        let command = shell_command(&words);
        if execution.grid.coredump.unwrap_or_default() {
            Ok(format!("ulimit -c unlimited; {command}"))
        } else {
            Ok(command)
        }
    }

    fn job_argv(&self, name: &str, wrapped: String, mpi: bool) -> io::Result<Vec<String>> {
        let mut words = self.scheduler_args()?;
        self.add_logs(&mut words)?;
        words.extend(["--job-name".into(), name.into(), "--wrap".into(), wrapped]);
        if mpi {
            let nodes = self.options.execution.grid.nodes();
            words.extend([format!("--nodes={nodes}"), format!("--ntasks={nodes}")]);
        }
        Ok(words)
    }

    pub fn command_argv(
        &self,
        command: &Command,
        dependency: Option<&JobId>,
    ) -> io::Result<Vec<String>> {
        let mut words = self.job_argv(
            &command.job_uuid,
            self.wrapped_command(command)?,
            command.mpi_support,
        )?;
        add_dependency(&mut words, dependency);
        Ok(words)
    }

    fn checkpoint_payload(&self, command: &Command, number: usize) -> io::Result<String> {
        if let Some(runner) = self.checkpoint_runner {
            let words = runner(number, command)?;
            if words.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "missing Slurm checkpoint command",
                ));
            }
            return Ok(shell_command(&words));
        }

        // Exported commands can be run without a separate workflow launcher.
        let mut script = String::from("set -e\n");
        if let Some(cleanup) = cleanup_plan(self.options, command)? {
            let [output_root, tmp_root] = cleanup.roots;
            let output_root = path_string(&output_root)?;
            let tmp_root = path_string(&tmp_root)?;
            let output_children = shell_quote(output_root.trim_end_matches('/'));
            let tmp_children = shell_quote(tmp_root.trim_end_matches('/'));
            let output_root = shell_quote(&output_root);
            let tmp_root = shell_quote(&tmp_root);
            script.push_str(&format!(
                "check_cleanup_path() {{\n    resolved=$(realpath -m -- \"$1\" && printf x)\n    resolved=\"${{resolved%??}}\"\n    case \"$resolved\" in\n        {output_root}|{tmp_root}) ;;\n        {output_children}/*|{tmp_children}/*) return 0 ;;\n    esac\n    printf '%s\\n' \"Invalid SPAdes cleanup path: $1\" >&2\n    exit 1\n}}\n",
            ));
            let paths = cleanup
                .targets
                .iter()
                .map(|path| path_string(path).map(|name| shell_quote(&name)))
                .collect::<io::Result<Vec<_>>>()?;
            for path in &paths {
                script.push_str(&format!("check_cleanup_path {path}\n"));
            }
            for path in paths {
                script.push_str(&format!(
                    "if [ -L {path} ] || [ -f {path} ]; then rm -f -- {path}; elif [ -d {path} ]; then rm -rf -- {path}; fi\n",
                ));
            }
        }
        for output in &command.output_files {
            let path = shell_quote(&path_string(output)?);
            let message = shell_quote(&format!(
                "{} finished abnormally. {} was not found",
                command.stage,
                output.display(),
            ));
            script.push_str(&format!(
                "[ -f {path} ] || {{ printf '%s\\n' {message} >&2; exit 1; }}\n"
            ));
        }
        let checkpoint = self.options.checkpoint_path(number, &command.short_name);
        let directory = checkpoint.parent().unwrap_or_else(|| Path::new("."));
        let directory = shell_quote(&path_string(directory)?);
        let checkpoint = shell_quote(&path_string(&checkpoint)?);
        script.push_str(&format!("mkdir -p -- {directory}\ntouch -- {checkpoint}"));
        Ok(script)
    }

    fn submission_plan(&self, commands: &[Command]) -> io::Result<SubmissionPlan> {
        let stop_after = self.options.stop_after.as_ref().map(ToString::to_string);
        let mut plan = SubmissionPlan {
            argv: Vec::new(),
            stopped_after: None,
        };
        for (number, command) in commands.iter().enumerate() {
            if should_skip(self.options, number, command) {
                continue;
            }
            if !command.is_noop() {
                plan.argv.push(self.command_argv(command, None)?);
            }
            let checkpoint = self.checkpoint_payload(command, number)?;
            let name = format!("{}_touch", command.job_uuid);
            plan.argv.push(self.job_argv(&name, checkpoint, false)?);
            if let Some(target) = &stop_after
                && should_stop(target, command)
            {
                plan.stopped_after = Some(target.clone());
                break;
            }
        }
        Ok(plan)
    }

    pub fn submit(&self, commands: &[Command], log: &mut dyn Write) -> io::Result<Submission> {
        let plan = self.submission_plan(commands)?;
        let mut jobs = Vec::with_capacity(plan.argv.len());
        for mut words in plan.argv {
            add_dependency(&mut words, jobs.last());
            writeln!(log, "Submit cluster job: {}", shell_command(&words))?;
            log.flush()?;
            let reply = process::Command::new(&words[0])
                .args(&words[1..])
                .output()?;
            log.write_all(&reply.stderr)?;
            if !reply.status.success() {
                log.write_all(&reply.stdout)?;
                return Err(io::Error::other(ProcessFailure {
                    program: words[0].clone(),
                    status: reply.status,
                }));
            }
            let text = std::str::from_utf8(&reply.stdout)
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
            let job = text.parse::<JobId>()?;
            writeln!(log, "Submitted job {job}")?;
            jobs.push(job);
        }
        if let Some(target) = &plan.stopped_after {
            writeln!(
                log,
                "Skipping the rest of the SPAdes pipeline (--stop-after was set to '{target}')."
            )?;
        }
        log.flush()?;
        Ok(Submission {
            jobs,
            stopped_after: plan.stopped_after,
        })
    }

    fn wait_argv(&self) -> io::Result<Vec<String>> {
        let mut words = vec![
            "sbatch".into(),
            "--parsable".into(),
            "--wait".into(),
            "--open-mode=append".into(),
            "--kill-on-invalid-dep=yes".into(),
            "--job-name".into(),
            "spades-wait".into(),
            "--partition".into(),
            self.options.execution.grid.queue().to_owned(),
            "--wrap".into(),
            "true".into(),
        ];
        self.add_logs(&mut words)?;
        Ok(words)
    }

    pub fn join(&self, job: &JobId, log: &mut dyn Write) -> io::Result<()> {
        let mut words = self.wait_argv()?;
        add_dependency(&mut words, Some(job));
        executor_base::run_process(&words, log)
    }

    pub fn kill(&self, job: &JobId, log: &mut dyn Write) -> io::Result<()> {
        let mut words = vec!["scancel".into()];
        if let Some(cluster) = &job.cluster {
            words.extend(["--clusters".into(), cluster.clone()]);
        }
        words.push(job.id.to_string());
        executor_base::run_process(&words, log)
    }

    pub fn dump_commands(&self, commands: &[Command], output: &Path) -> io::Result<()> {
        let plan = self.submission_plan(commands)?;
        let wait = if !plan.argv.is_empty() && self.options.execution.grid.wait.unwrap_or_default()
        {
            Some(self.wait_argv()?)
        } else {
            None
        };
        let mut writer = BufWriter::new(File::create(output)?);
        writeln!(writer, "#!/bin/sh\nset -eu\n{SUBMISSION_FUNCTION}")?;
        for words in plan.argv.into_iter().chain(wait) {
            writeln!(writer, "submit_job {}", shell_command(&words))?;
        }
        writer.flush()
    }
}

fn add_dependency(words: &mut Vec<String>, dependency: Option<&JobId>) {
    if let Some(job) = dependency {
        words.extend(["--dependency".into(), format!("afterok:{}", job.id)]);
        if let Some(cluster) = &job.cluster {
            words.extend(["--clusters".into(), cluster.clone()]);
        }
    }
}

fn path_string(path: &Path) -> io::Result<String> {
    path.to_str().map(str::to_owned).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a UTF-8 path", path.display()),
        )
    })
}
