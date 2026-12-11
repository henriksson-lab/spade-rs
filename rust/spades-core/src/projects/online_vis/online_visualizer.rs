// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::create_dir_all;
use std::io::{self, BufRead, Write};
use std::ops::ControlFlow;
use std::path::{Path, PathBuf};

use crate::common::configs::{config_common::InfoTree, launch_info::Dataset};
use crate::common::pipeline::graph_pack::GraphPackOptions;
use crate::include::k_range::{MAX_K, MIN_K};

use super::{
    argument_list::ArgumentList,
    base_commands,
    command::{Command, CommandFlow},
    command_mapping::CommandMapping,
    debruijn_environment::DebruijnEnvironment,
    errors::fire_generic_error,
    history::History,
    loaded_environments::LoadedEnvironments,
};

pub struct VisConfig {
    pub k: u32,
    pub workdir: PathBuf,
    pub graph_pack: GraphPackOptions,
    pub max_memory: Option<usize>,
}

impl VisConfig {
    pub fn from_path(path: &Path) -> io::Result<Self> {
        let info = InfoTree::from_path(path)?;
        let k: u32 = info.get("K")?;
        if !(MIN_K..MAX_K).contains(&(k as usize)) || k % 2 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "K must be odd and within the supported k-mer range",
            ));
        }
        let library_count = match info.get_optional::<PathBuf>("dataset")? {
            Some(dataset) => {
                let info = InfoTree::from_path(&dataset)?;
                let directory = dataset.parent().unwrap_or_else(|| Path::new(""));
                Dataset::load(&info, directory)?.reads.lib_count()
            }
            None => 0,
        };
        Ok(Self {
            k,
            workdir: PathBuf::from("tmp"),
            graph_pack: GraphPackOptions {
                library_count,
                flanking_range: info.get_optional("flanking_range")?.unwrap_or(50),
                max_mapping_gap: info
                    .get_optional("pos.max_mapping_gap")?
                    .unwrap_or_default(),
                max_gap_diff: info.get_optional("pos.max_gap_diff")?.unwrap_or_default(),
                nthreads: info
                    .get_optional::<usize>("max_threads")?
                    .unwrap_or(1)
                    .max(1),
            },
            max_memory: info
                .get_optional::<usize>("max_memory")?
                .map(|gigabytes| gigabytes.saturating_mul(1 << 30)),
        })
    }
}

pub struct OnlineVisualizer {
    pub(crate) config: VisConfig,
    pub(crate) current: Option<String>,
    pub(crate) loaded: LoadedEnvironments<DebruijnEnvironment>,
    pub(crate) commands: CommandMapping,
    pub(crate) history: History,
    command_depth: usize,
}

impl OnlineVisualizer {
    pub const PROMPT: &str = "GAF$> ";

    pub fn new(config: VisConfig) -> Self {
        Self {
            config,
            current: None,
            loaded: LoadedEnvironments::new(),
            commands: CommandMapping::default(),
            history: History::default(),
            command_depth: 0,
        }
    }

    pub fn init(&mut self, specific: &[Command]) -> io::Result<()> {
        create_dir_all(&self.config.workdir)?;
        for &command in base_commands::COMMANDS.iter().chain(specific) {
            self.commands.add_command(command)?;
        }
        Ok(())
    }

    pub fn current_environment(&self) -> Option<&DebruijnEnvironment> {
        self.loaded.get(self.current.as_ref()?)
    }

    pub fn current_environment_mut(&mut self) -> Option<&mut DebruijnEnvironment> {
        self.loaded.get_mut(self.current.as_ref()?)
    }

    pub fn execute_line(
        &mut self,
        command: &str,
        store_processed: bool,
        out: &mut dyn Write,
    ) -> CommandFlow {
        const MAX_COMMAND_DEPTH: usize = 64;
        if self.command_depth >= MAX_COMMAND_DEPTH {
            fire_generic_error(out, "Batch or replay nesting limit exceeded")?;
            return Ok(ControlFlow::Continue(()));
        }
        let mut arguments = ArgumentList::new(command);
        let Some(processed) = arguments.preprocess(&self.history, out)? else {
            return Ok(ControlFlow::Continue(()));
        };
        let Some(invocation) = arguments.get_all_arguments().first() else {
            return Ok(ControlFlow::Continue(()));
        };
        let Some(call) = self.commands.get_command(invocation, out)? else {
            return Ok(ControlFlow::Continue(()));
        };
        self.command_depth += 1;
        let outcome = call.execute(self, &arguments, out);
        self.command_depth -= 1;
        if !matches!(&outcome, Ok(ControlFlow::Break(()))) {
            self.history.add_entry(if store_processed {
                processed
            } else {
                command.to_owned()
            });
        }
        outcome
    }

    fn read_line(
        input: &mut dyn BufRead,
        out: &mut dyn Write,
        interactive: bool,
        line: &mut String,
    ) -> io::Result<bool> {
        writeln!(out, "[end]")?;
        if interactive {
            write!(out, "{}", Self::PROMPT)?;
        }
        out.flush()?;
        line.clear();
        Ok(input.read_line(line)? != 0)
    }

    pub fn run(
        &mut self,
        input: &mut dyn BufRead,
        out: &mut dyn Write,
        interactive: bool,
        batch: Option<&Path>,
    ) -> io::Result<()> {
        if let Some(batch) = batch {
            let command = format!("batch {}", batch.display());
            if self.execute_line(&command, false, out)?.is_break() {
                return out.flush();
            }
        }
        let mut line = String::new();
        #[cfg(all(target_os = "linux", target_has_atomic = "64"))]
        let mut terminal = interactive
            .then(|| {
                super::standard_vis::TerminalInput::open(self.commands.get_command_names_list())
            })
            .flatten();
        loop {
            #[cfg(all(target_os = "linux", target_has_atomic = "64"))]
            let terminal_line = if let Some(terminal) = terminal.as_mut() {
                writeln!(out, "[end]")?;
                out.flush()?;
                line.clear();
                Some(terminal.read_line(&self.history, &mut line))
            } else {
                None
            };
            #[cfg(not(all(target_os = "linux", target_has_atomic = "64")))]
            let terminal_line: Option<bool> = None;
            let has_line = match terminal_line {
                Some(value) => value,
                None => Self::read_line(input, out, interactive, &mut line)?,
            };
            if !has_line {
                break;
            }
            match self.execute_line(line.trim_end_matches(['\r', '\n']), false, out) {
                Ok(ControlFlow::Break(())) => break,
                Ok(ControlFlow::Continue(())) => {}
                Err(error) => fire_generic_error(out, error)?,
            }
        }
        out.flush()
    }
}
