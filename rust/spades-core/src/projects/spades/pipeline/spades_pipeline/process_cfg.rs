// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::HashMap, fs, io, path::Path};

struct VarMetadata<'a> {
    line_num: usize,
    indent: &'a str,
}

fn skip_info_comment(line: &str) -> &str {
    line.split_once(';').map_or(line, |(data, _)| data).trim()
}

fn skip_double_quotes(line: &str) -> String {
    line.strip_suffix('"').map_or_else(
        || line.to_owned(),
        |content| content.trim_end().replacen('"', "", 1),
    )
}

pub const fn bool_to_str(value: bool) -> &'static str {
    if value { "true" } else { "false" }
}

pub fn process_spaces(value: &str) -> String {
    if !value.is_empty()
        && !value
            .chars()
            .any(|c| c.is_whitespace() || matches!(c, '"' | '\\' | ';' | '{' | '}'))
    {
        return value.to_owned();
    }

    let mut quoted = String::with_capacity(value.len() + 2);
    quoted.push('"');
    for symbol in value.chars() {
        match symbol {
            '\\' | '"' => {
                quoted.push('\\');
                quoted.push(symbol);
            }
            '\n' => quoted.push_str("\\n"),
            '\r' => quoted.push_str("\\r"),
            '\t' => quoted.push_str("\\t"),
            _ => quoted.push(symbol),
        }
    }
    quoted.push('"');
    quoted
}

fn vars_from_lines<'a>(lines: &[&'a str]) -> HashMap<String, VarMetadata<'a>> {
    let mut variables = HashMap::new();
    for (line_num, &line) in lines.iter().enumerate() {
        let contents = skip_double_quotes(skip_info_comment(line));
        if let Some(name) = contents.split_whitespace().next()
            && name.starts_with(|c: char| c.is_alphabetic() || c == '_')
        {
            let indent = &line[..line.len() - line.trim_start().len()];
            variables.insert(name.to_owned(), VarMetadata { line_num, indent });
        }
    }
    variables
}

pub fn substitute_params<'a>(
    filename: &Path,
    variables: impl IntoIterator<Item = (&'a str, String)>,
) -> io::Result<()> {
    let initial = fs::read_to_string(filename)?;
    let mut lines: Vec<_> = initial.split_inclusive('\n').collect();
    let metadata = vars_from_lines(&lines);
    let replacements = variables
        .into_iter()
        .map(|(key, value)| {
            let var = metadata.get(key).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Couldn't find {key} in {}", filename.display()),
                )
            })?;
            Ok((var.line_num, format!("{}{key} {value}\n", var.indent)))
        })
        .collect::<io::Result<Vec<_>>>()?;
    for (line, replacement) in &replacements {
        lines[*line] = replacement;
    }
    fs::write(filename, lines.concat())
}

pub fn copy_configs(source: &Path, destination: &Path) -> io::Result<()> {
    fs::create_dir_all(destination)?;
    for entry in fs::read_dir(source)? {
        let entry = entry?;
        let output = destination.join(entry.file_name());
        if entry.path().is_dir() {
            copy_configs(&entry.path(), &output)?;
        } else {
            fs::copy(entry.path(), output)?;
        }
    }
    Ok(())
}
