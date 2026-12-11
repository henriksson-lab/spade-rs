// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::{File, write};
use std::io::{self, BufRead, BufReader, Write};
use std::ops::ControlFlow;
use std::path::Path;

use super::argument_list::ArgumentList;
use super::command::{Command, CommandFlow};
use super::debruijn_environment::DebruijnEnvironment;
use super::errors::{
    check_env_is_correct, check_file_exists, fire_generic_error, fire_number_out_of_bounds,
};
use super::online_visualizer::OnlineVisualizer;

pub const COMMANDS: &[Command] = &[
    Command::system("null", "Nothing to do here", 0, null),
    Command::system(
        "help",
        "help [<command_name>]\nShow available commands or help for one command.",
        0,
        help,
    ),
    Command::system("exit", "exit\nExit GAF.", 0, exit),
    Command::system(
        "load",
        "load <environment_name> <path_to_saves> [<k-value>]\nLoad a native graph pack by its filename prefix.",
        2,
        load,
    ),
    Command::system(
        "switch_env",
        "switch_env <environment_name>\nSwitch to a loaded environment.",
        1,
        switch_env,
    ),
    Command::system("list", "list\nList loaded graph environments.", 0, list),
    Command::system(
        "replay",
        "replay [<number_of_commands_back>]\nRun a previous command (default: 1).",
        0,
        replay,
    ),
    Command::system(
        "log",
        "log [<number_of_commands>]\nShow prior commands.",
        0,
        log,
    ),
    Command::system(
        "save",
        "save <number_of_commands> <filename>\nSave the specified suffix of the command history.",
        2,
        save_batch,
    ),
    Command::system(
        "batch",
        "batch <filename>\nRun commands from a file.",
        1,
        batch,
    ),
];

fn null(_: &mut OnlineVisualizer, _: &ArgumentList, _: &mut dyn Write) -> CommandFlow {
    Ok(ControlFlow::Continue(()))
}

fn help(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    if let Some(name) = args.get_all_arguments().get(1) {
        if let Some(command) = vis
            .commands
            .get_command(name, out)?
            .filter(|command| command.invocation_string() != "null")
        {
            writeln!(out, "{}", command.usage())?;
        }
    } else {
        writeln!(out, "Welcome to GAF (Graph Analysis Framework).")?;
        writeln!(out, "Enter `help <command_name>` for help with a command.")?;
        for name in vis.commands.get_command_names_list() {
            writeln!(out, "{name}")?;
        }
    }
    Ok(ControlFlow::Continue(()))
}

fn exit(_: &mut OnlineVisualizer, _: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    writeln!(out, "Exiting")?;
    Ok(ControlFlow::Break(()))
}

fn load(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    let args = args.get_all_arguments();
    let name = &args[1];
    let saves = Path::new(&args[2]);
    let k = if let Some(value) = args.get(3) {
        match value.parse::<u32>() {
            Ok(k) => k,
            Err(_) => {
                fire_generic_error(out, format_args!("The argument `{value}' is not a number"))?;
                return Ok(ControlFlow::Continue(()));
            }
        }
    } else {
        vis.config.k
    };
    writeln!(out, "Loading {name} {}", saves.display())?;
    if !check_env_is_correct(out, saves, k)? {
        return Ok(ControlFlow::Continue(()));
    }
    if vis.loaded.contains_key(name) {
        writeln!(
            out,
            "Name {name} already exists\nMaybe you want to switch to this environment? {name}\nPlease try again"
        )?;
        return Ok(ControlFlow::Continue(()));
    }
    let env = DebruijnEnvironment::new(
        name.clone(),
        saves.to_owned(),
        k,
        &vis.config.workdir,
        vis.config.graph_pack,
    )?;
    vis.loaded.insert(name.clone(), env);
    vis.current = Some(name.clone());
    Ok(ControlFlow::Continue(()))
}

fn switch_env(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    let name = &args.get_all_arguments()[1];
    if vis.loaded.contains_key(name) {
        vis.current = Some(name.clone());
        writeln!(out, "Switching to {name}")?;
    } else {
        fire_generic_error(out, format_args!("Name {name} does not exist"))?;
    }
    Ok(ControlFlow::Continue(()))
}

fn list(vis: &mut OnlineVisualizer, _: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    writeln!(out, "Environments :")?;
    for name in vis.loaded.keys() {
        writeln!(out, " {name}")?;
    }
    if let Some(current) = vis.current_environment() {
        writeln!(out, "Current environment is {}", current.str())?;
    } else {
        writeln!(out, "Current environment was not set")?;
    }
    Ok(ControlFlow::Continue(()))
}

fn history_count(
    out: &mut dyn Write,
    argument: Option<&String>,
    default: usize,
) -> io::Result<Option<usize>> {
    let Some(value) = argument else {
        return Ok(Some(default));
    };
    match value.parse() {
        Ok(count) => Ok(Some(count)),
        Err(_) => {
            fire_generic_error(out, format_args!("The argument `{value}' is not a number"))?;
            Ok(None)
        }
    }
}

fn replay(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    let Some(number) = history_count(out, args.get_all_arguments().get(1), 1)? else {
        return Ok(ControlFlow::Continue(()));
    };
    let Some(command) = vis.history.previous(number).map(str::to_owned) else {
        fire_number_out_of_bounds(out, number)?;
        return Ok(ControlFlow::Continue(()));
    };
    writeln!(
        out,
        "Executing the command {number} command(s) before... \n{command}"
    )?;
    vis.execute_line(&command, true, out)
}

fn log(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    let argument = args.get_all_arguments().get(1);
    if let Some(number) = history_count(out, argument, vis.history.size())? {
        let prefix = if argument.is_some() { " " } else { "" };
        for command in vis.history.suffix(number) {
            writeln!(out, "{prefix}{command}")?;
        }
    }
    Ok(ControlFlow::Continue(()))
}

fn save_batch(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    let args = args.get_all_arguments();
    if let Some(number) = history_count(out, args.get(1), vis.history.size())? {
        write(&args[2], vis.history.suffix(number).join("\n"))?;
    }
    Ok(ControlFlow::Continue(()))
}

fn batch(vis: &mut OnlineVisualizer, args: &ArgumentList, out: &mut dyn Write) -> CommandFlow {
    let path = Path::new(&args.get_all_arguments()[1]);
    if !check_file_exists(out, path)? {
        return Ok(ControlFlow::Continue(()));
    }
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if !line.is_empty() {
            writeln!(out, "> {line}")?;
            if vis.execute_line(&line, true, out)?.is_break() {
                return Ok(ControlFlow::Break(()));
            }
        }
    }
    Ok(ControlFlow::Continue(()))
}
