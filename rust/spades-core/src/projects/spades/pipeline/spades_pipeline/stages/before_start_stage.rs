// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::BTreeSet, io, path::Path};

use super::super::commands_parser::{Command, read_commands_from_yaml};

pub const SHORT_NAME: &str = "before_start";

pub fn get_command(previous_plan: Option<&Path>) -> io::Result<Command> {
    let mut command = Command::new("Before start", SHORT_NAME, "true", Vec::new(), false);
    if let Some(previous_plan) = previous_plan {
        let previous = match read_commands_from_yaml(previous_plan) {
            Ok(commands) => commands,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(command),
            Err(error) => return Err(error),
        };
        let mut seen = BTreeSet::new();
        command.del_after = previous
            .into_iter()
            .flat_map(|stage| stage.del_after)
            .filter(|path| seen.insert(path.clone()))
            .collect();
    }
    Ok(command)
}
