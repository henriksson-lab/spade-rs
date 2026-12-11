// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufRead, BufReader},
    path::Path,
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    Trace,
    Debug,
    #[default]
    Info,
    Warn,
    Error,
}

#[derive(Default)]
pub struct Properties {
    default_level: Level,
    levels: BTreeMap<String, Level>,
}

impl Properties {
    pub fn from_path(path: &Path) -> io::Result<Self> {
        let reader = BufReader::new(File::open(path)?);
        let mut properties = Self::default();
        for line in reader.lines() {
            let line = line?;
            let entry = line.trim();
            if entry.is_empty() || entry.starts_with('#') {
                continue;
            }
            let (source, level) = entry.split_once('=').ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid log file property entry: {entry}"),
                )
            })?;
            let level = match level.trim().to_ascii_uppercase().as_str() {
                "TRACE" => Level::Trace,
                "DEBUG" => Level::Debug,
                "INFO" => Level::Info,
                "WARN" => Level::Warn,
                "ERROR" => Level::Error,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid log file level description: {}", level.trim()),
                    ));
                }
            };
            properties.levels.insert(source.trim().to_owned(), level);
        }
        properties.default_level = properties
            .levels
            .get("default")
            .copied()
            .unwrap_or_default();
        Ok(properties)
    }

    pub fn need_log(&self, desired_level: Level, source: &str) -> bool {
        desired_level
            >= self
                .levels
                .get(source)
                .copied()
                .unwrap_or(self.default_level)
    }
}
