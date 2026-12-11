// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::HashSet,
    fs::{self, File},
    io::{self, BufReader, Write},
    path::{Path, PathBuf},
    thread,
    time::UNIX_EPOCH,
};

use flate2::{Compression, GzBuilder};
use serde_yaml::Value;
use tempfile::NamedTempFile;

fn remove_not_corrected_reads(output_dir: &Path) -> io::Result<()> {
    let files = match fs::read_dir(output_dir) {
        Ok(files) => files,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(error),
    };
    for file in files {
        let file = file?;
        if file
            .file_name()
            .to_str()
            .is_some_and(|name| name.ends_with(".bad.fastq") && !name.starts_with('.'))
        {
            fs::remove_file(file.path())?;
        }
    }
    Ok(())
}

fn invalid_dataset(message: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn load_dataset(path: &Path) -> io::Result<Vec<Value>> {
    serde_yaml::from_reader(BufReader::new(File::open(path)?)).map_err(invalid_dataset)
}

fn parent_directory(path: &Path) -> &Path {
    path.parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

fn gzip_file(input: &Path, output: &Path) -> io::Result<()> {
    let mut source = BufReader::new(File::open(input)?);
    let modified = source
        .get_ref()
        .metadata()?
        .modified()
        .ok()
        .and_then(|time| time.duration_since(UNIX_EPOCH).ok())
        .and_then(|elapsed| u32::try_from(elapsed.as_secs()).ok())
        .unwrap_or_default();
    let mut target = NamedTempFile::new_in(parent_directory(output))?;
    let mut gzip = GzBuilder::new().mtime(modified);
    if let Some(name) = input.file_name() {
        gzip = gzip.filename(name.as_encoded_bytes());
    }
    let mut archive = gzip.write(target.as_file_mut(), Compression::new(7));
    io::copy(&mut source, &mut archive)?;
    archive.finish()?.flush()?;
    target.persist(output).map_err(|error| error.error)?;
    Ok(())
}

fn collect_reads_to_compress(dataset: &mut [Value]) -> io::Result<Vec<(PathBuf, PathBuf)>> {
    let mut files = Vec::new();
    let mut unique = HashSet::new();
    for library in dataset {
        let library = library
            .as_mapping_mut()
            .ok_or_else(|| invalid_dataset("expected a corrected read library"))?;
        for (key, value) in library {
            if !key.as_str().is_some_and(|key| key.ends_with("reads")) {
                continue;
            }
            let reads = value
                .as_sequence_mut()
                .ok_or_else(|| invalid_dataset("expected a list of corrected read files"))?;
            for entry in reads {
                let source = entry
                    .as_str()
                    .ok_or_else(|| invalid_dataset("expected a corrected read file path"))?;
                let destination = format!("{source}.gz");
                if unique.insert(PathBuf::from(source)) {
                    files.push((PathBuf::from(source), PathBuf::from(&destination)));
                }
                *entry = Value::String(destination);
            }
        }
    }
    Ok(files)
}

pub fn compress_dataset_files(
    input_file: &Path,
    max_threads: usize,
    log: &mut dyn Write,
    not_used_yaml_file: Option<&Path>,
    output_dir: &Path,
    gzip_output: bool,
) -> io::Result<()> {
    let mut dataset = load_dataset(input_file)?;
    remove_not_corrected_reads(output_dir)?;
    let mut compressed = Vec::new();
    if gzip_output {
        compressed = collect_reads_to_compress(&mut dataset)?;
        writeln!(log, "\n== Compressing corrected reads (with gzip)")?;
        write!(log, "\n== Files to compress: [")?;
        for (index, (file, _)) in compressed.iter().enumerate() {
            if index != 0 {
                write!(log, ", ")?;
            }
            write!(log, "{file:?}")?;
        }
        writeln!(log, "]")?;
        for (file, _) in &compressed {
            if !file.is_file() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!(
                        "something went wrong and file with corrected reads ({}) is missing!",
                        file.display()
                    ),
                ));
            }
        }
        if !compressed.is_empty() {
            let files_per_worker = compressed.len().div_ceil(max_threads.max(1));
            thread::scope(|scope| {
                let workers: Vec<_> = compressed
                    .chunks(files_per_worker)
                    .map(|files| {
                        scope.spawn(|| files.iter().try_for_each(|(from, to)| gzip_file(from, to)))
                    })
                    .collect();
                for worker in workers {
                    worker
                        .join()
                        .map_err(|_| io::Error::other("gzip worker panicked"))??;
                }
                Ok::<_, io::Error>(())
            })?;
            writeln!(log, "\n== Files compression is finished")?;
        }
    }
    if let Some(path) = not_used_yaml_file {
        dataset.extend(load_dataset(path)?);
        writeln!(
            log,
            "\n== Info about datasets not used in error correction stage is loaded"
        )?;
    }
    if gzip_output || not_used_yaml_file.is_some() {
        let mut output = NamedTempFile::new_in(parent_directory(input_file))?;
        serde_yaml::to_writer(output.as_file_mut(), &dataset).map_err(invalid_dataset)?;
        output.as_file_mut().flush()?;
        output.persist(input_file).map_err(|error| error.error)?;
        for (file, _) in compressed {
            fs::remove_file(file)?;
        }
        writeln!(log, "\n== Dataset yaml file is updated")?;
    }
    Ok(())
}
