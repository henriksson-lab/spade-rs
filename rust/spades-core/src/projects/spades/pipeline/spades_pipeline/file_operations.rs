// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeMap, HashSet},
    fs::{self, File},
    io::{self, BufReader, BufWriter, Write},
    path::{Component, Path, PathBuf},
};

use serde::{Deserialize, Deserializer, Serialize};

use crate::common::library::{
    library::SequencingLibraryBase,
    library_fwd::{LibraryOrientation, LibraryType},
};

use super::{
    options_storage::{
        InputFile, InputLibrary, READS_TYPES_USED_IN_CONSTRUCTION, READS_TYPES_USED_IN_RNA_SEQ,
        ReadFormat, WorkflowOptions,
    },
    support::open_input,
};

#[derive(Deserialize, Serialize)]
struct LibraryYaml {
    #[serde(rename = "type")]
    kind: LibraryType,
    #[serde(default, skip_serializing_if = "undefined_orientation")]
    orientation: LibraryOrientation,
    #[serde(
        default,
        deserialize_with = "deserialize_library_number",
        skip_serializing_if = "Option::is_none"
    )]
    number: Option<i64>,
    #[serde(rename = "left reads", default, skip_serializing_if = "Vec::is_empty")]
    left: Vec<PathBuf>,
    #[serde(rename = "right reads", default, skip_serializing_if = "Vec::is_empty")]
    right: Vec<PathBuf>,
    #[serde(
        rename = "interlaced reads",
        default,
        skip_serializing_if = "Vec::is_empty"
    )]
    interlaced: Vec<PathBuf>,
    #[serde(
        rename = "merged reads",
        default,
        skip_serializing_if = "Vec::is_empty"
    )]
    merged: Vec<PathBuf>,
    #[serde(
        rename = "single reads",
        default,
        skip_serializing_if = "Vec::is_empty"
    )]
    single: Vec<PathBuf>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    aux: Vec<PathBuf>,
    #[serde(
        rename = "read formats",
        default,
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    formats: BTreeMap<PathBuf, String>,
}

fn deserialize_library_number<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<Option<i64>, D::Error> {
    // The Python workflow writes library numbers as quoted scalars with the !!int tag.
    let value = serde_yaml::Value::deserialize(deserializer)?;
    serde_yaml::from_value(value).map_err(serde::de::Error::custom)
}

fn undefined_orientation(orientation: &LibraryOrientation) -> bool {
    *orientation == LibraryOrientation::Undefined
}

fn read_format_extension(format: ReadFormat) -> &'static str {
    match format {
        ReadFormat::Fastq => "fastq",
        ReadFormat::FastqGzip => "fastq.gz",
        ReadFormat::Fasta => "fasta",
        ReadFormat::FastaGzip => "fasta.gz",
        ReadFormat::Bam => "bam",
        ReadFormat::Sra => "sra",
        ReadFormat::Gfa => "gfa",
    }
}

fn invalid_data(error: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

impl LibraryYaml {
    fn into_input_library(self, index: usize, directory: &Path) -> io::Result<InputLibrary> {
        let files = |paths: Vec<PathBuf>| -> io::Result<Vec<InputFile>> {
            paths
                .into_iter()
                .map(|path| {
                    let format = self
                        .formats
                        .get(&path)
                        .map(|extension| {
                            ReadFormat::from_extension(extension).ok_or_else(|| {
                                invalid_data(format!(
                                    "Unrecognized read format {extension} for {}",
                                    path.display()
                                ))
                            })
                        })
                        .transpose()?;
                    Ok(InputFile {
                        path: absolute_input_path(&path, directory)?,
                        format,
                    })
                })
                .collect()
        };
        let number = match self.number {
            Some(number) if number != -1 => u32::try_from(number).map_err(invalid_data)?,
            _ => u32::try_from(index + 1).map_err(invalid_data)?,
        };
        Ok(InputLibrary {
            kind: self.kind,
            number,
            orientation: self.orientation,
            left: files(self.left)?,
            right: files(self.right)?,
            interlaced: files(self.interlaced)?,
            merged: files(self.merged)?,
            single: files(self.single)?,
            aux: files(self.aux)?,
        })
    }
}

impl From<&InputLibrary> for LibraryYaml {
    fn from(library: &InputLibrary) -> Self {
        let paths = |files: &[InputFile]| files.iter().map(|file| file.path.clone()).collect();
        let formats = library
            .files()
            .filter_map(|file| {
                file.format
                    .map(|format| (file.path.clone(), read_format_extension(format).to_owned()))
            })
            .collect();
        Self {
            kind: library.kind,
            orientation: library.orientation,
            number: Some(i64::from(library.number)),
            left: paths(&library.left),
            right: paths(&library.right),
            interlaced: paths(&library.interlaced),
            merged: paths(&library.merged),
            single: paths(&library.single),
            aux: paths(&library.aux),
            formats,
        }
    }
}

pub(in super::super) fn absolute_input_path(path: &Path, directory: &Path) -> io::Result<PathBuf> {
    let path = if let Ok(relative) = path.strip_prefix("~")
        && let Some(home) = std::env::home_dir()
    {
        home.join(relative)
    } else {
        directory.join(path)
    };
    let mut normalized = PathBuf::new();
    for component in std::path::absolute(path)?.components() {
        if component == Component::ParentDir {
            normalized.pop();
        } else {
            normalized.push(component.as_os_str());
        }
    }
    Ok(normalized)
}

pub fn relative2abs_paths(dataset: &mut [InputLibrary], directory: &Path) -> io::Result<()> {
    for library in dataset {
        for file in library
            .left
            .iter_mut()
            .chain(&mut library.right)
            .chain(&mut library.interlaced)
            .chain(&mut library.merged)
            .chain(&mut library.single)
            .chain(&mut library.aux)
        {
            file.path = absolute_input_path(&file.path, directory)?;
        }
    }
    Ok(())
}

pub fn read_input_dataset(path: &Path) -> io::Result<Vec<InputLibrary>> {
    let input = BufReader::new(File::open(path)?);
    let yaml: Vec<LibraryYaml> = serde_yaml::from_reader(input).map_err(invalid_data)?;
    let directory = path.parent().unwrap_or_else(|| Path::new(""));
    yaml.into_iter()
        .enumerate()
        .map(|(index, library)| library.into_input_library(index, directory))
        .collect()
}

pub fn write_input_dataset(path: &Path, dataset: &[InputLibrary]) -> io::Result<()> {
    let yaml: Vec<_> = dataset.iter().map(LibraryYaml::from).collect();
    let mut output = BufWriter::new(File::create(path)?);
    serde_yaml::to_writer(&mut output, &yaml).map_err(invalid_data)?;
    output.flush()
}

pub fn correct_dataset(dataset: &mut Vec<InputLibrary>) {
    dataset.retain(|library| library.files().next().is_some());
    for library in dataset {
        if library.kind == LibraryType::PairedEnd
            && library.left.is_empty()
            && library.right.is_empty()
            && library.interlaced.is_empty()
            && library.merged.is_empty()
        {
            library.kind = LibraryType::SingleReads;
            library.orientation = LibraryOrientation::Undefined;
        }
        if library.orientation == LibraryOrientation::Undefined {
            library.orientation = match library.kind {
                LibraryType::PairedEnd | LibraryType::HqMatePairs => LibraryOrientation::Fr,
                LibraryType::MatePairs => LibraryOrientation::Rf,
                _ => LibraryOrientation::Undefined,
            };
        }
    }
}

pub fn dataset_has_interlaced_reads(dataset: &[InputLibrary]) -> bool {
    dataset.iter().any(|library| !library.interlaced.is_empty())
}

pub fn dataset_has_additional_contigs(dataset: &[InputLibrary]) -> bool {
    dataset
        .iter()
        .any(|library| SequencingLibraryBase::is_contig_type(library.kind))
}

fn check_reads_file_format(
    file: &InputFile,
    kind: LibraryType,
    options: &WorkflowOptions,
) -> io::Result<ReadFormat> {
    let path = file.path.display();
    let format = file.effective_format().ok_or_else(|| {
        invalid_data(format!(
            "File with reads has unsupported format (FASTA, FASTQ, BAM, SRA, GFA): {path}"
        ))
    })?;
    #[cfg(not(all(unix, feature = "sra")))]
    if format == ReadFormat::Sra {
        return Err(crate::common::io::reads::parser::sra_unsupported());
    }
    if format == ReadFormat::Bam && !options.correction.ion_torrent {
        return Err(invalid_data(format!(
            "BAM format requires IonTorrent mode: {path}"
        )));
    }
    let long_reads = SequencingLibraryBase::is_long_read_type(kind)
        || matches!(
            kind,
            LibraryType::TrustedContigs | LibraryType::UntrustedContigs
        );
    if options.stages.correct_reads()
        && !options.mode.is_rna()
        && !long_reads
        && !matches!(
            format,
            ReadFormat::Fastq | ReadFormat::FastqGzip | ReadFormat::Bam
        )
    {
        return Err(invalid_data(format!(
            "Read error correction requires FASTQ (or IonTorrent BAM): {path}"
        )));
    }
    if SequencingLibraryBase::is_contig_type(kind)
        && !matches!(format, ReadFormat::Fasta | ReadFormat::FastaGzip)
    {
        return Err(invalid_data(format!(
            "File with additional contigs must be in FASTA format: {path}"
        )));
    }
    if kind == LibraryType::AssemblyGraph && format != ReadFormat::Gfa {
        return Err(invalid_data(format!(
            "File with the assembly graph must be in GFA format: {path}"
        )));
    }
    Ok(format)
}

fn check_file_not_empty(path: &Path, format: ReadFormat) -> io::Result<()> {
    let (compressed, fastq) = match format {
        ReadFormat::Fastq => (false, true),
        ReadFormat::FastqGzip => (true, true),
        ReadFormat::Fasta => (false, false),
        ReadFormat::FastaGzip => (true, false),
        ReadFormat::Bam | ReadFormat::Sra => return Ok(()),
        ReadFormat::Gfa => {
            return Err(invalid_data(format!(
                "Expected reads in {}",
                path.display()
            )));
        }
    };
    let mut reader = open_input(path, compressed)?;
    let mut line = String::new();
    if reader.read_line(&mut line)? == 0 {
        return Err(invalid_data(format!("File is empty: {}", path.display())));
    }
    if !line.trim().starts_with(if fastq { '@' } else { '>' }) {
        return Err(invalid_data(format!(
            "{} is not a valid {} file",
            path.display(),
            if fastq { "FASTQ" } else { "FASTA" }
        )));
    }
    if !fastq {
        return Ok(());
    }

    let mut sequence_length = 0;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            return Err(invalid_data(format!(
                "No FASTQ quality separator in {}",
                path.display()
            )));
        }
        if line.starts_with('+') {
            break;
        }
        sequence_length += line.trim().chars().count();
    }
    let mut quality_length = 0;
    while quality_length < sequence_length {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        quality_length += line.trim().chars().count();
    }
    if quality_length != sequence_length {
        return Err(invalid_data(format!(
            "Sequence and quality lengths differ in the first FASTQ read in {}",
            path.display()
        )));
    }
    Ok(())
}

pub fn check_dataset_reads(dataset: &[InputLibrary], options: &WorkflowOptions) -> io::Result<()> {
    let mut paths = HashSet::new();
    for library in dataset {
        if library.left.len() != library.right.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "The number of left and right read files differs for library {}",
                    library.number
                ),
            ));
        }
        for file in library.files() {
            if !file.path.to_str().is_some_and(str::is_ascii) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Path contains non-ASCII characters: {}",
                        file.path.display()
                    ),
                ));
            }
            match file.path.metadata() {
                Ok(metadata) if metadata.is_file() => {}
                Ok(_) => {
                    return Err(io::Error::new(
                        io::ErrorKind::NotFound,
                        format!("Read file not found: {}", file.path.display()),
                    ));
                }
                Err(error) => {
                    return Err(io::Error::new(
                        error.kind(),
                        format!("Cannot access read file {}: {error}", file.path.display()),
                    ));
                }
            };
            let format = check_reads_file_format(file, library.kind, options)?;
            if READS_TYPES_USED_IN_CONSTRUCTION.contains(&library.kind) {
                check_file_not_empty(&file.path, format)?;
            }
            if !paths.insert(&file.path) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Read file was specified at least twice: {}",
                        file.path.display()
                    ),
                ));
            }
        }
    }
    if paths.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Specify at least one read file",
        ));
    }
    if !dataset
        .iter()
        .any(|library| READS_TYPES_USED_IN_CONSTRUCTION.contains(&library.kind))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Specify at least one primary library (paired-end, single, or HQ mate-pairs); supplementary long reads do not count as primary",
        ));
    }
    if options.mode.is_rna()
        && dataset
            .iter()
            .any(|library| !READS_TYPES_USED_IN_RNA_SEQ.contains(&library.kind))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Unsupported read library type for RNA-Seq mode",
        ));
    }
    if options.mode.is_meta() && options.stages.assemble() && !options.mode.is_rna_viral() {
        let count_of = |types: &[LibraryType]| {
            dataset
                .iter()
                .filter(|library| types.contains(&library.kind))
                .count()
                .max(1)
        };
        let short = count_of(&[LibraryType::PairedEnd]);
        let graph = count_of(&[LibraryType::AssemblyGraph]);
        let long = count_of(&[LibraryType::PacBioReads, LibraryType::NanoporeReads]);
        if dataset.len() > short + graph + long {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "metaSPAdes expects paired-end reads with optional PacBio or Nanopore reads",
            ));
        }
    }
    Ok(())
}

macro_rules! test_read_asset {
    ($directory:literal, $file:literal) => {
        (
            $file,
            include_bytes!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../spades/src/projects/spades/",
                $directory,
                "/",
                $file
            )) as &[u8],
        )
    };
}

pub fn materialize_bundled_test(
    options: &WorkflowOptions,
    mut additional: Vec<InputLibrary>,
) -> io::Result<Vec<InputLibrary>> {
    let (directory, [left, right]) = if options.mode.is_plasmid() {
        (
            "test_dataset_plasmid",
            [
                test_read_asset!("test_dataset_plasmid", "pl1.fq.gz"),
                test_read_asset!("test_dataset_plasmid", "pl2.fq.gz"),
            ],
        )
    } else {
        (
            "test_dataset",
            [
                test_read_asset!("test_dataset", "ecoli_1K_1.fq.gz"),
                test_read_asset!("test_dataset", "ecoli_1K_2.fq.gz"),
            ],
        )
    };
    let directory = std::path::absolute(options.output_dir.join(directory))?;
    fs::create_dir_all(&directory)?;
    let write = |(filename, bytes): (&str, &[u8])| -> io::Result<InputFile> {
        let path = directory.join(filename);
        fs::write(&path, bytes)?;
        Ok(InputFile { path, format: None })
    };
    let index = additional
        .iter()
        .position(|library| library.kind == LibraryType::PairedEnd && library.number == 1)
        .unwrap_or_else(|| {
            additional.push(InputLibrary::new(LibraryType::PairedEnd, 1));
            additional.len() - 1
        });
    additional[index].left.push(write(left)?);
    additional[index].right.push(write(right)?);
    Ok(additional)
}
