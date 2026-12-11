// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::File,
    io::{self, BufRead, BufReader, Write},
    path::Path,
};

const WARNINGS: [&str; 2] = ["== Warning == ", " WARN "];
const ERRORS: [&str; 2] = ["== Error == ", " ERROR "];
const SUMMARY_PREFIX: &str = " * ";

#[derive(Default)]
struct Messages {
    pipeline: Vec<String>,
    core: Vec<String>,
}

fn get_important_messages_from_log(path: &Path, markers: [&str; 2]) -> io::Result<Messages> {
    let mut messages = Messages::default();
    let [pipeline_marker, core_marker] = markers;
    for line in BufReader::new(File::open(path)?).split(b'\n') {
        let line = line?;
        let line = String::from_utf8_lossy(&line);
        if line.starts_with(SUMMARY_PREFIX) {
            continue;
        }
        if let Some((_, suffix)) = line.split_once(pipeline_marker) {
            if !messages
                .pipeline
                .iter()
                .any(|entry| entry.ends_with(suffix.trim()))
            {
                messages
                    .pipeline
                    .push(line.replace(pipeline_marker, "").trim().to_owned());
            }
        } else if let Some(suffix) = line
            .strip_prefix(core_marker.trim_start())
            .or_else(|| line.split_once(core_marker).map(|(_, suffix)| suffix))
            && !messages
                .core
                .iter()
                .any(|entry| entry.ends_with(suffix.trim()))
        {
            messages.core.push(line.trim().to_owned());
        }
    }
    Ok(messages)
}

pub(super) fn log_warnings(path: &Path, log: &mut dyn Write, with_error: bool) -> io::Result<bool> {
    log.flush()?;
    // Resumed runs append to the workflow log. Ignore old summary rows so
    // earlier warnings are retained and repeated messages appear only once.
    let warnings = get_important_messages_from_log(path, WARNINGS)?;
    if warnings.pipeline.is_empty() && warnings.core.is_empty() {
        return Ok(false);
    }
    let errors = with_error
        .then(|| get_important_messages_from_log(path, ERRORS))
        .transpose()?;
    let warning_path = path.with_file_name("warnings.log");
    let mut warning_file = File::create(&warning_path)?;
    let status = if with_error { " abnormally and" } else { "" };
    writeln!(
        log,
        "\n======= SPAdes pipeline finished{status} WITH WARNINGS!"
    )?;

    let mut summary = Vec::new();
    writeln!(summary)?;
    for (heading, messages) in [
        ("Pipeline warnings", warnings.pipeline),
        ("Error correction and assembling warnings", warnings.core),
    ] {
        if !messages.is_empty() {
            writeln!(summary, "=== {heading}:")?;
            for message in messages {
                writeln!(summary, "{SUMMARY_PREFIX}{message}")?;
            }
        }
    }
    writeln!(
        summary,
        "======= Warnings saved to {}",
        warning_path.display()
    )?;
    warning_file.write_all(&summary)?;
    log.write_all(&summary)?;
    if let Some(errors) = errors {
        writeln!(log, "\n=== ERRORs:")?;
        for error in errors.core.into_iter().chain(errors.pipeline) {
            writeln!(log, "{SUMMARY_PREFIX}{error}")?;
        }
    }
    Ok(true)
}
