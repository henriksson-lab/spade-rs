// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    io::{self, Write},
    path::Path,
};

use super::super::{
    commands_parser::{Command, write_commands_to_sh},
    options_storage::WorkflowOptions,
};
use super::executor_base::{self, CommandDispatch, ExecutionOutcome};

pub struct Executor<'a> {
    options: &'a WorkflowOptions,
}

impl<'a> Executor<'a> {
    pub fn new(options: &'a WorkflowOptions) -> Self {
        Self { options }
    }

    pub fn execute(
        &self,
        commands: &[Command],
        log: &mut dyn Write,
        mut dispatch: impl FnMut(&Command, &mut dyn Write) -> io::Result<CommandDispatch>,
    ) -> io::Result<ExecutionOutcome> {
        executor_base::execute(self.options, commands, log, |command, log| {
            writeln!(log, "\n== Running: {}\n", command.sh_str())?;
            if dispatch(command, log)? == CommandDispatch::External {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("local stage {} has no library action", command.short_name),
                ));
            }
            Ok(())
        })
    }

    pub fn dump_commands(&self, commands: &[Command], output_file: &Path) -> io::Result<()> {
        write_commands_to_sh(commands, output_file)
    }
}
