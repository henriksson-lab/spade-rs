// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::hash_map::RandomState,
    fs::File,
    hash::BuildHasher,
    io::{self, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Command {
    #[serde(rename = "STAGE", alias = "stage")]
    pub stage: String,
    pub path: String,
    pub args: Vec<String>,
    pub short_name: String,
    #[serde(default)]
    pub config_dir: PathBuf,
    #[serde(default)]
    pub mpi_support: bool,
    #[serde(default)]
    pub job_uuid: String,
    #[serde(default)]
    pub del_after: Vec<PathBuf>,
    #[serde(default)]
    pub output_files: Vec<PathBuf>,
}

impl Command {
    pub fn new(
        stage: impl Into<String>,
        short_name: impl Into<String>,
        path: impl Into<String>,
        args: Vec<String>,
        mpi_support: bool,
    ) -> Self {
        let stage = stage.into();
        let job_uuid = generate_job_uuid(&stage, mpi_support);
        Self {
            stage,
            path: path.into(),
            args,
            short_name: short_name.into(),
            config_dir: PathBuf::new(),
            mpi_support,
            job_uuid,
            del_after: Vec::new(),
            output_files: Vec::new(),
        }
    }

    fn to_list_with(&self, subcommand: &str) -> Vec<String> {
        let mut words = Vec::with_capacity(self.args.len() + 2);
        if self.path.contains("{spades_core}") {
            let executable = format!("spades{}", std::env::consts::EXE_SUFFIX);
            words.push(self.path.replace("{spades_core}", &executable));
            words.push(subcommand.into());
        } else {
            words.push(self.path.clone());
        }
        words.extend_from_slice(&self.args);
        words
    }

    pub fn to_list(&self) -> Vec<String> {
        self.to_list_with("core")
    }

    pub fn to_mpi_list(&self) -> Vec<String> {
        self.to_list_with("hpc")
    }

    pub fn sh_str(&self) -> String {
        shell_command(&self.to_list())
    }

    pub fn mpi_sh_str(&self) -> String {
        shell_command(&self.to_mpi_list())
    }

    pub fn is_noop(&self) -> bool {
        self.path == "true" && self.args.is_empty()
    }

    fn to_dict(&self, mpi: bool) -> Self {
        let mut record = self.clone();
        if record.path.contains("{spades_core}") {
            let subcommand = if mpi { "hpc" } else { "core" };
            let mut invocation = self.to_list_with(subcommand).into_iter();
            record.path = invocation.next().expect("command executable");
            record.args = invocation.collect();
        }
        record
    }
}

fn generate_job_uuid(stage: &str, mpi: bool) -> String {
    const CHARACTERS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789";
    let prefix = if mpi { "hpcSPAdes" } else { "SPAdes" };
    let mut name = format!("{prefix}_{}_", stage.replace(' ', "_"));
    let state = RandomState::new();
    for position in 0..32 {
        let index = state.hash_one(position) as usize % CHARACTERS.len();
        name.push(char::from(CHARACTERS[index]));
    }
    name
}

pub fn shell_quote(argument: &str) -> String {
    if !argument.is_empty()
        && argument
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || b"/._-+:,=".contains(&byte))
    {
        return argument.to_owned();
    }
    format!("'{}'", argument.replace('\'', "'\"'\"'"))
}

pub fn shell_command(words: &[String]) -> String {
    words
        .iter()
        .map(|word| shell_quote(word))
        .collect::<Vec<_>>()
        .join(" ")
}

fn write_shell(commands: &[Command], output_file: &Path, mpi: bool) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(output_file)?);
    writeln!(output, "set -e")?;
    for command in commands {
        let line = if mpi {
            command.mpi_sh_str()
        } else {
            command.sh_str()
        };
        writeln!(output, "{line}")?;
    }
    output.flush()
}

pub fn write_commands_to_sh(commands: &[Command], output_file: &Path) -> io::Result<()> {
    write_shell(commands, output_file, false)
}

pub fn write_commands_to_mpi_sh(commands: &[Command], output_file: &Path) -> io::Result<()> {
    write_shell(commands, output_file, true)
}

fn write_yaml(commands: &[Command], output_file: &Path, mpi: bool) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(output_file)?);
    let commands: Vec<_> = commands
        .iter()
        .map(|command| command.to_dict(mpi))
        .collect();
    serde_yaml::to_writer(&mut output, &commands).map_err(io::Error::other)?;
    output.flush()
}

pub fn write_commands_to_yaml(commands: &[Command], output_file: &Path) -> io::Result<()> {
    write_yaml(commands, output_file, false)
}

pub fn write_commands_to_mpi_yaml(commands: &[Command], output_file: &Path) -> io::Result<()> {
    write_yaml(commands, output_file, true)
}

pub fn read_commands_from_yaml(input_file: &Path) -> io::Result<Vec<Command>> {
    let input = BufReader::new(File::open(input_file)?);
    let mut commands: Vec<Command> = serde_yaml::from_reader(input)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    for command in &mut commands {
        if command.job_uuid.is_empty() {
            command.job_uuid = generate_job_uuid(&command.stage, command.mpi_support);
        }
    }
    Ok(commands)
}
