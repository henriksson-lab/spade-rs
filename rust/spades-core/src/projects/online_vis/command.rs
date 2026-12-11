// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};
use std::ops::ControlFlow;
use std::path::PathBuf;

use super::{
    argument_list::ArgumentList, debruijn_environment::DebruijnEnvironment,
    errors::fire_not_enough_arguments, online_visualizer::OnlineVisualizer,
};

pub type Args = [String];
pub type CommandFlow = io::Result<ControlFlow<()>>;
pub type SystemCommand = fn(&mut OnlineVisualizer, &ArgumentList, &mut dyn Write) -> CommandFlow;
pub type LocalCommand =
    fn(&mut DebruijnEnvironment, &ArgumentList, &mut dyn Write) -> io::Result<()>;

#[derive(Clone, Copy)]
enum Kind {
    System(SystemCommand),
    Local(LocalCommand),
}

#[derive(Clone, Copy)]
pub struct Command {
    invocation: &'static str,
    usage: &'static str,
    min_arguments: usize,
    kind: Kind,
}

impl Command {
    pub const fn system(
        invocation: &'static str,
        usage: &'static str,
        min_arguments: usize,
        run: SystemCommand,
    ) -> Self {
        Self {
            invocation,
            usage,
            min_arguments,
            kind: Kind::System(run),
        }
    }

    pub const fn local(
        invocation: &'static str,
        usage: &'static str,
        min_arguments: usize,
        run: LocalCommand,
    ) -> Self {
        Self {
            invocation,
            usage,
            min_arguments,
            kind: Kind::Local(run),
        }
    }

    pub fn invocation_string(self) -> &'static str {
        self.invocation
    }

    pub fn usage(self) -> &'static str {
        self.usage
    }

    fn check_enough_arguments(self, args: &ArgumentList, out: &mut dyn Write) -> io::Result<bool> {
        let enough = args.get_all_arguments().len() > self.min_arguments;
        if !enough {
            fire_not_enough_arguments(out)?;
        }
        Ok(enough)
    }

    pub fn execute(
        self,
        visualizer: &mut OnlineVisualizer,
        args: &ArgumentList,
        out: &mut dyn Write,
    ) -> CommandFlow {
        match self.kind {
            Kind::System(run) if self.check_enough_arguments(args, out)? => {
                return run(visualizer, args, out);
            }
            Kind::System(_) => {}
            Kind::Local(run) if args.option("all") == "true" => {
                if self.check_enough_arguments(args, out)? {
                    for env in visualizer.loaded.values_mut() {
                        run(env, args, out)?;
                    }
                }
            }
            Kind::Local(run) => {
                if let Some(env) = visualizer.current_environment_mut() {
                    if self.check_enough_arguments(args, out)? {
                        run(env, args, out)?;
                    }
                } else {
                    writeln!(out, "The environment is not loaded")?;
                }
            }
        }
        Ok(ControlFlow::Continue(()))
    }
}

pub fn try_fetch_folder(
    env: &DebruijnEnvironment,
    args: &Args,
    argument: usize,
) -> io::Result<PathBuf> {
    let folder = args
        .get(argument)
        .map_or_else(|| env.folder().to_path_buf(), PathBuf::from);
    if !folder.as_os_str().is_empty() {
        std::fs::create_dir_all(&folder)?;
    }
    Ok(folder)
}
