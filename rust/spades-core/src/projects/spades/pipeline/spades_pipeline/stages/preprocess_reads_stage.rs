// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::OsString,
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

use crate::common::library::library::SequencingLibraryBase;

use super::super::{
    file_operations::{
        dataset_has_additional_contigs, dataset_has_interlaced_reads, relative2abs_paths,
        write_input_dataset,
    },
    options_storage::{
        InputFile, InputLibrary, ReadFormat, THRESHOLD_FOR_BREAKING_ADDITIONAL_CONTIGS,
        WorkflowOptions,
    },
    supplemetary::{preprocess_contigs, preprocess_interlaced_reads},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PreprocessReadStep {
    Start,
    Interlaced,
    AdditionalContigs,
    Finish,
}

impl PreprocessReadStep {
    pub fn short_name(self) -> &'static str {
        match self {
            Self::Start => "preprocess_start",
            Self::Interlaced => "preprocess_12",
            Self::AdditionalContigs => "preprocess_ac",
            Self::Finish => "preprocess_finish",
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Start | Self::Finish => "Preprocess reads",
            Self::Interlaced => "Preprocess interlaced reads",
            Self::AdditionalContigs => "Preprocess additional contigs",
        }
    }
}

fn manifest_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn manifest_path(path: &Path) -> io::Result<&str> {
    path.to_str()
        .filter(|text| !text.contains(['\n', '\r']))
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Cannot write preprocessing path {} to the arguments file",
                    path.display()
                ),
            )
        })
}

fn file_stem(path: &Path) -> io::Result<&Path> {
    path.file_stem().map(Path::new).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Expected an input filename, got {}", path.display()),
        )
    })
}

fn with_suffix(destination: &Path, basename: &Path, suffix: &str) -> PathBuf {
    let mut name = OsString::from(basename.as_os_str());
    name.push(suffix);
    destination.join(name)
}

fn input_format(file: &InputFile) -> io::Result<(bool, bool)> {
    match file.effective_format() {
        Some(ReadFormat::Fastq) => Ok((false, true)),
        Some(ReadFormat::FastqGzip) => Ok((true, true)),
        Some(ReadFormat::Fasta) => Ok((false, false)),
        Some(ReadFormat::FastaGzip) => Ok((true, false)),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Expected a FASTA or FASTQ input file, got {}",
                file.path.display()
            ),
        )),
    }
}

struct InterlacedUpdate {
    input: PathBuf,
    left: PathBuf,
    right: PathBuf,
    compressed: bool,
    is_fastq: bool,
}

fn split_interlaced_reads(
    dataset: &mut [InputLibrary],
    destination: &Path,
) -> io::Result<Vec<InterlacedUpdate>> {
    let mut updates = Vec::new();
    for library in dataset {
        for file in library.interlaced.drain(..) {
            let (compressed, is_fastq) = input_format(&file)?;
            let mut basename = file_stem(&file.path)?;
            if compressed {
                basename = file_stem(basename)?;
            }
            let (left_suffix, right_suffix) = if is_fastq {
                ("_1.fastq", "_2.fastq")
            } else {
                ("_1.fasta", "_2.fasta")
            };
            let left = with_suffix(destination, basename, left_suffix);
            let right = with_suffix(destination, basename, right_suffix);
            library.left.push(InputFile {
                path: left.clone(),
                format: None,
            });
            library.right.push(InputFile {
                path: right.clone(),
                format: None,
            });
            updates.push(InterlacedUpdate {
                input: file.path,
                left,
                right,
                compressed,
                is_fastq,
            });
        }
    }
    Ok(updates)
}

fn generate_interlaced_config(path: &Path, updates: &[InterlacedUpdate]) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for update in updates {
        writeln!(
            output,
            "{}\n{}\n{}\n{}\n{}",
            manifest_path(&update.input)?,
            manifest_path(&update.left)?,
            manifest_path(&update.right)?,
            manifest_bool(update.compressed),
            manifest_bool(update.is_fastq),
        )?;
    }
    output.flush()
}

struct ContigUpdate {
    input: PathBuf,
    output: PathBuf,
    compressed: bool,
}

fn process_ns_in_additional_contigs(
    dataset: &mut [InputLibrary],
    destination: &Path,
) -> io::Result<Vec<ContigUpdate>> {
    let mut updates = Vec::new();
    for library in dataset
        .iter_mut()
        .filter(|library| SequencingLibraryBase::is_contig_type(library.kind))
    {
        for file in &mut library.single {
            let (compressed, is_fastq) = input_format(file)?;
            if is_fastq {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Expected FASTA for additional contigs in {}",
                        file.path.display()
                    ),
                ));
            }
            let basename = if file.format.is_some() {
                file.path.file_name().map(Path::new).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Expected an additional contig filename",
                    )
                })?
            } else {
                let basename = file_stem(&file.path)?;
                if compressed {
                    file_stem(basename)?
                } else {
                    basename
                }
            };
            let output = with_suffix(destination, basename, ".fasta");
            let old = std::mem::replace(
                file,
                InputFile {
                    path: output.clone(),
                    format: None,
                },
            );
            updates.push(ContigUpdate {
                input: old.path,
                output,
                compressed,
            });
        }
    }
    Ok(updates)
}

fn generate_contigs_config(path: &Path, updates: &[ContigUpdate]) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for update in updates {
        writeln!(
            output,
            "{}\n{}\n{}",
            manifest_bool(update.compressed),
            manifest_path(&update.input)?,
            manifest_path(&update.output)?,
        )?;
    }
    output.flush()
}

pub struct PreprocessReadsStage {
    dataset_yaml: PathBuf,
    destination: PathBuf,
    interlaced_args: Option<PathBuf>,
    contigs_args: Option<PathBuf>,
}

impl PreprocessReadsStage {
    pub fn generate_config(
        options: &WorkflowOptions,
        dataset: &mut [InputLibrary],
    ) -> io::Result<Option<Self>> {
        let has_interlaced = dataset_has_interlaced_reads(dataset);
        let has_additional_contigs = dataset_has_additional_contigs(dataset);
        if !has_interlaced && !has_additional_contigs {
            return Ok(None);
        }

        let output_dir = std::path::absolute(&options.output_dir)?;
        let destination = output_dir.join("split_input");
        let tmp_dir = destination.join("tmp");
        let dataset_yaml = output_dir.join("input_dataset.yaml");
        let split_interlaced = has_interlaced && options.stages.correct_reads();
        let interlaced_args = split_interlaced.then(|| tmp_dir.join("interlaced"));
        let contigs_args = has_additional_contigs.then(|| tmp_dir.join("contigs"));

        let mut updated = dataset.to_vec();
        relative2abs_paths(&mut updated, Path::new("."))?;
        let interlaced = if split_interlaced {
            split_interlaced_reads(&mut updated, &destination)?
        } else {
            Vec::new()
        };
        let contigs = process_ns_in_additional_contigs(&mut updated, &destination)?;

        fs::create_dir_all(tmp_dir)?;
        if let Some(path) = &interlaced_args {
            generate_interlaced_config(path, &interlaced)?;
        }
        if let Some(path) = &contigs_args {
            generate_contigs_config(path, &contigs)?;
        }
        write_input_dataset(&dataset_yaml, &updated)?;
        dataset.clone_from_slice(&updated);
        Ok(Some(Self {
            dataset_yaml,
            destination,
            interlaced_args,
            contigs_args,
        }))
    }

    pub fn dataset_yaml(&self) -> &Path {
        &self.dataset_yaml
    }

    pub fn steps(&self) -> impl Iterator<Item = PreprocessReadStep> {
        [
            Some(PreprocessReadStep::Start),
            self.interlaced_args
                .as_ref()
                .map(|_| PreprocessReadStep::Interlaced),
            self.contigs_args
                .as_ref()
                .map(|_| PreprocessReadStep::AdditionalContigs),
            Some(PreprocessReadStep::Finish),
        ]
        .into_iter()
        .flatten()
    }

    pub fn execute_step(&self, step: PreprocessReadStep, log: &mut dyn Write) -> io::Result<()> {
        match step {
            PreprocessReadStep::Start | PreprocessReadStep::Finish => {}
            PreprocessReadStep::Interlaced => {
                if let Some(args) = &self.interlaced_args {
                    preprocess_interlaced_reads::main(args, &self.destination, log)?;
                }
            }
            PreprocessReadStep::AdditionalContigs => {
                if let Some(args) = &self.contigs_args {
                    preprocess_contigs::main(
                        args,
                        &self.destination,
                        THRESHOLD_FOR_BREAKING_ADDITIONAL_CONTIGS,
                        log,
                    )?;
                }
            }
        }
        Ok(())
    }

    pub fn execute(&self, log: &mut dyn Write) -> io::Result<()> {
        for step in self.steps() {
            self.execute_step(step, log)?;
        }
        Ok(())
    }
}
