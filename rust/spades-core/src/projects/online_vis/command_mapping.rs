// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, btree_map::Entry};
use std::io::{self, Write};

use super::command::Command;

#[derive(Default)]
pub struct CommandMapping {
    commands: BTreeMap<&'static str, Command>,
}

impl CommandMapping {
    pub fn get_command(&self, name: &str, out: &mut dyn Write) -> io::Result<Option<Command>> {
        if let Some(&command) = self.commands.get(name) {
            return Ok(Some(command));
        }
        writeln!(out, "No such command `{name}`, try again")?;
        Ok(self.commands.get("null").copied())
    }

    pub fn add_command(&mut self, command: Command) -> io::Result<()> {
        let invocation = command.invocation_string();
        match self.commands.entry(invocation) {
            Entry::Vacant(slot) => {
                slot.insert(command);
                Ok(())
            }
            Entry::Occupied(_) => Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("Cannot add a command with existing name `{invocation}'"),
            )),
        }
    }

    pub fn get_command_names_list(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.commands.keys().copied().filter(|&name| name != "null")
    }
}
