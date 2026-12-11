// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    io::{self, Write},
    path::Path,
};

use super::super::{
    commands_parser::{Command, shell_command, write_commands_to_mpi_sh},
    options_storage::WorkflowOptions,
};
use super::{
    executor_base::{self, CommandDispatch, ExecutionOutcome},
    executor_local,
};

pub struct Executor<'a> {
    options: &'a WorkflowOptions,
}

impl<'a> Executor<'a> {
    pub fn new(options: &'a WorkflowOptions) -> Self {
        Self { options }
    }

    pub fn command_argv(&self, command: &Command) -> Vec<String> {
        if !command.mpi_support {
            return command.to_list();
        }
        let grid = &self.options.execution.grid;
        let mut words = vec![
            "mpiexec".into(),
            "--bind-to".into(),
            "none".into(),
            "-np".into(),
            grid.nodes().to_string(),
        ];
        if grid.valgrind.unwrap_or_default() {
            words.push("valgrind".into());
        }
        words.extend(command.to_mpi_list());
        words
    }

    pub fn execute(
        &self,
        commands: &[Command],
        log: &mut dyn Write,
        mut dispatch: impl FnMut(&Command, &mut dyn Write) -> io::Result<CommandDispatch>,
    ) -> io::Result<ExecutionOutcome> {
        executor_base::execute(self.options, commands, log, |command, log| {
            if command.mpi_support {
                let words = self.command_argv(command);
                writeln!(log, "\n== Running: {}\n", shell_command(&words))?;
                executor_base::run_process(&words, log)
            } else {
                executor_local::run_command(command, log, &mut dispatch)
            }
        })
    }

    pub fn dump_commands(&self, commands: &[Command], output_file: &Path) -> io::Result<()> {
        write_commands_to_mpi_sh(commands, output_file)
    }
}
