// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::{self, File},
    io::{self, BufRead, BufWriter, Write},
    path::{Path, PathBuf},
};

use super::spades_iteration_stage::{IterationStage, info_path};
use crate::projects::spades::pipeline::spades_pipeline::{
    options_storage::{
        ASSEMBLY_GRAPH_NAME, ASSEMBLY_GRAPH_NAME_GFA, BGC_STATS_NAME, CONTIGS_NAME, CONTIGS_PATHS,
        DOMAIN_GRAPH_NAME, FILTERING_TYPES, InputFile, InputLibrary, K_MERS_150, K_MERS_250,
        K_MERS_PLASMID_100, K_MERS_PLASMID_LONG, K_MERS_RNA, K_MERS_SHORT, KmerIterations, MAX_K,
        MIN_K, READS_TYPES_USED_IN_CONSTRUCTION, RNA_MAX_LOWER_K, RNA_MIN_K, ReadFormat,
        SCAFFOLDS_NAME, SCAFFOLDS_PATHS, SECONDARY_CONTIGS_NAME, SECONDARY_SCAFFOLDS_NAME,
        SECONDARY_SCAFFOLDS_PATHS, SEWAGE_LINEAGES, TRANSCRIPTS_NAME, TRANSCRIPTS_PATHS,
        WorkflowMode, WorkflowOptions,
    },
    supplemetary::{copy_files, plasmid_glue},
    support::open_input,
};

pub(crate) const READS_TO_SAMPLE: usize = 10_000;
const READ_LENGTH_DIFFERENCE: f64 = 25.0;

fn invalid_reads(path: &Path, problem: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("{}: {problem}", path.display()),
    )
}

// Python's launcher measures the stripped sequence lines and checks FASTQ
// quality lengths. It only parses a fixed number of records from each file.
pub fn get_max_reads_length(file: &InputFile, sample_size: usize) -> io::Result<usize> {
    let (fastq, gzip) = match file.effective_format() {
        Some(ReadFormat::Sra) => return Ok(100),
        Some(ReadFormat::Fastq) => (true, false),
        Some(ReadFormat::FastqGzip) => (true, true),
        Some(ReadFormat::Fasta) => (false, false),
        Some(ReadFormat::FastaGzip) => (false, true),
        _ => {
            return Err(invalid_reads(
                &file.path,
                "expected a FASTA or FASTQ reads file",
            ));
        }
    };
    let compressed_path = file
        .path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz") || ext.eq_ignore_ascii_case("gzip"));
    let input = open_input(&file.path, gzip || compressed_path)?;
    let mut lines = input.lines().peekable();
    let mut longest = None::<usize>;
    for _ in 0..sample_size {
        let Some(header) = lines.next().transpose()? else {
            break;
        };
        let header_marker = if fastq { '@' } else { '>' };
        if !header.trim_start().starts_with(header_marker) {
            let description = if fastq {
                "invalid FASTQ header"
            } else {
                "invalid FASTA header"
            };
            return Err(invalid_reads(&file.path, description));
        }
        let mut length = 0;
        if fastq {
            loop {
                let Some(line) = lines.next().transpose()? else {
                    return Err(invalid_reads(&file.path, "missing FASTQ separator"));
                };
                if line.starts_with('+') {
                    break;
                }
                length += line.trim().chars().count();
            }
            let mut quality_length = 0;
            while let Some(Ok(line)) = lines.peek() {
                let count = line.trim().chars().count();
                if count > length - quality_length {
                    break;
                }
                quality_length += count;
                lines.next();
            }
            if lines.peek().is_some_and(Result::is_err) {
                lines.next().transpose()?;
            }
            if quality_length != length {
                return Err(invalid_reads(
                    &file.path,
                    "FASTQ sequence and quality lengths differ",
                ));
            }
        } else {
            while let Some(line) =
                lines.next_if(|line| !matches!(line, Ok(line) if line.starts_with('>')))
            {
                length += line?.trim().chars().count();
            }
        }
        longest = Some(longest.map_or(length, |current| length.max(current)));
    }
    longest.ok_or_else(|| invalid_reads(&file.path, "reads file contains no records"))
}

fn get_reads_files(libraries: &[InputLibrary]) -> impl Iterator<Item = &InputFile> {
    libraries
        .iter()
        .filter(|lib| READS_TYPES_USED_IN_CONSTRUCTION.contains(&lib.kind))
        .flat_map(|lib| {
            lib.left
                .iter()
                .chain(&lib.right)
                .chain(&lib.interlaced)
                .chain(&lib.single)
        })
}

fn no_sampled_reads() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "no unmerged reads were available for estimating the primary read length",
    )
}

pub fn get_reads_length(libraries: &[InputLibrary]) -> io::Result<usize> {
    get_reads_length_with_log(libraries, &mut io::stderr().lock())
}

fn get_reads_length_with_log(libraries: &[InputLibrary], log: &mut dyn Write) -> io::Result<usize> {
    let lengths = get_reads_files(libraries)
        .map(|file| get_max_reads_length(file, READS_TO_SAMPLE))
        .collect::<io::Result<Vec<_>>>()?;
    let min = lengths.iter().copied().min().ok_or_else(no_sampled_reads)?;
    let average = lengths.iter().map(|&len| len as f64).sum::<f64>() / lengths.len() as f64;
    for len in lengths {
        if (len as f64 - average).abs() > READ_LENGTH_DIFFERENCE {
            writeln!(
                log,
                "== Warning == read lengths differ more than allowable. Length: {:.6}. Avg. length: {average:.6}.",
                len as f64
            )?;
        }
    }
    Ok(min)
}

pub fn get_primary_max_reads_length(libraries: &[InputLibrary]) -> io::Result<usize> {
    get_reads_files(libraries)
        .try_fold(None, |max: Option<usize>, file| {
            let length = get_max_reads_length(file, READS_TO_SAMPLE)?;
            Ok::<_, io::Error>(Some(max.map_or(length, |current| length.max(current))))
        })?
        .ok_or_else(no_sampled_reads)
}

fn lengths_below(k_mers: &[u8], read_length: usize) -> Vec<u8> {
    k_mers
        .iter()
        .copied()
        .filter(|&k| usize::from(k) < read_length)
        .collect()
}

pub fn update_k_mers_in_special_cases(
    current: &[u8],
    read_length: usize,
    auto_k_allowed: bool,
) -> Vec<u8> {
    if auto_k_allowed && read_length >= 250 {
        K_MERS_250.to_vec()
    } else if auto_k_allowed && read_length >= 150 {
        K_MERS_150.to_vec()
    } else {
        lengths_below(current, read_length)
    }
}

pub fn reveal_original_k_mers(
    original: &KmerIterations,
    read_length: usize,
    options: &WorkflowOptions,
) -> Vec<u8> {
    if let KmerIterations::Explicit(values) = original {
        return lengths_below(values, read_length);
    }
    let mut original_options = options.clone();
    original_options.k_mers = original.clone();
    let values = update_k_mers_in_special_cases(
        K_MERS_SHORT,
        read_length,
        original_options.auto_k_allowed(),
    );
    lengths_below(&values, read_length)
}

pub fn rna_k_values(libraries: &[InputLibrary]) -> io::Result<Vec<u8>> {
    rna_k_values_with_log(libraries, &mut io::stderr().lock())
}

fn rna_k_values_with_log(libraries: &[InputLibrary], log: &mut dyn Write) -> io::Result<Vec<u8>> {
    let read_length = get_reads_length_with_log(libraries, log)?;
    writeln!(log, "Reads length: {read_length}")?;
    let mut upper = (read_length / 2) as i64 - 1;
    if upper % 2 == 0 {
        upper -= 1;
    }
    let mut lower =
        (read_length / 3).clamp(usize::from(RNA_MIN_K), usize::from(RNA_MAX_LOWER_K)) as u8;
    if lower % 2 == 0 {
        lower -= 1;
    }
    let use_iterative = upper > i64::from(lower);

    if upper < i64::from(RNA_MIN_K) {
        writeln!(
            log,
            "== Warning == auto K value ({upper}) is too small, recommended to be at least {RNA_MIN_K}."
        )?;
        if read_length <= usize::from(RNA_MIN_K) {
            writeln!(
                log,
                "== Warning == read length is too small ({read_length}), but keeping current K value anyway. Consider setting K manually."
            )?;
        } else {
            upper = i64::from(RNA_MIN_K);
        }
    }
    upper = upper.min(i64::from(MAX_K));
    if upper < i64::from(MIN_K) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("read length {read_length} cannot produce a positive RNA k-mer size"),
        ));
    }
    if use_iterative {
        Ok(vec![lower, upper as u8])
    } else {
        Ok(vec![upper as u8])
    }
}

fn generate_k_for_rna(
    options: &WorkflowOptions,
    libraries: &[InputLibrary],
    log: &mut dyn Write,
) -> io::Result<Vec<u8>> {
    if options.correction.ion_torrent {
        Ok(K_MERS_RNA.to_vec())
    } else {
        rna_k_values_with_log(libraries, log)
    }
}

fn generate_k_for_rnaviral(libraries: &[InputLibrary], log: &mut dyn Write) -> io::Result<Vec<u8>> {
    let mut values = rna_k_values_with_log(libraries, log)?;
    if values[0] == RNA_MAX_LOWER_K {
        values.insert(0, K_MERS_RNA[0]);
    }
    if values[0] > 21 {
        values.insert(0, 21);
    }
    Ok(values)
}

pub fn generate_k(options: &WorkflowOptions, libraries: &[InputLibrary]) -> io::Result<Vec<u8>> {
    generate_k_with_log(options, libraries, &mut io::stderr().lock())
}

fn generate_k_with_log(
    options: &WorkflowOptions,
    libraries: &[InputLibrary],
    log: &mut dyn Write,
) -> io::Result<Vec<u8>> {
    let values = match (&options.k_mers, options.mode) {
        (KmerIterations::Explicit(values), _) => values.clone(),
        (_, WorkflowMode::CoronaSewage) => vec![55],
        (_, WorkflowMode::Rna) => generate_k_for_rna(options, libraries, log)?,
        (_, WorkflowMode::RnaViral | WorkflowMode::Corona) => {
            generate_k_for_rnaviral(libraries, log)?
        }
        _ => K_MERS_SHORT.to_vec(),
    };
    finalize_k_values(
        options,
        values,
        || get_primary_max_reads_length(libraries),
        log,
    )
}

pub(crate) fn generate_k_with_read_length(
    options: &WorkflowOptions,
    max_read_length: usize,
) -> io::Result<Vec<u8>> {
    let values = match &options.k_mers {
        KmerIterations::Explicit(values) => values.clone(),
        _ => K_MERS_SHORT.to_vec(),
    };
    finalize_k_values(options, values, || Ok(max_read_length), &mut io::sink())
}

fn finalize_k_values(
    options: &WorkflowOptions,
    mut values: Vec<u8>,
    max_read_length: impl FnOnce() -> io::Result<usize>,
    log: &mut dyn Write,
) -> io::Result<Vec<u8>> {
    if values.is_empty()
        || values
            .iter()
            .any(|k| !(MIN_K..=MAX_K).contains(k) || k % 2 == 0)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "k-mer sizes must be odd and between 1 and 127",
        ));
    }

    let mode = options.mode;
    if !mode.is_sewage()
        && !mode.is_rna()
        && !mode.is_rna_viral()
        && !options.correction.ion_torrent
    {
        let read_length = max_read_length()?;
        writeln!(log, "Reads length: {read_length}")?;
        if options.auto_k_allowed() {
            values = if mode.is_plasmid() {
                if read_length >= 150 {
                    K_MERS_PLASMID_LONG
                } else {
                    K_MERS_PLASMID_100
                }
                .to_vec()
            } else if read_length >= 250 {
                K_MERS_250.to_vec()
            } else if read_length >= 150 {
                K_MERS_150.to_vec()
            } else {
                values
            };
        }
        let usable = lengths_below(&values, read_length);
        if usable.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "all k-mer sizes ({values:?}) are greater than or equal to the estimated read length ({read_length}), nothing to assemble with. Read lengths are estimated by sampling the start of each file."
                ),
            ));
        }
        if usable != values {
            writeln!(
                log,
                "K-mer sizes were set to {usable:?} for estimated read length {read_length}"
            )?;
        }
        values = usable;
    }
    values.sort_unstable();
    Ok(values)
}

#[derive(Clone, Debug)]
pub struct SpadesOutputFiles {
    pub result_contigs: PathBuf,
    pub result_scaffolds: PathBuf,
    pub result_graph: PathBuf,
    pub result_graph_gfa: PathBuf,
    pub result_contigs_paths: PathBuf,
    pub result_scaffolds_paths: PathBuf,
    pub result_transcripts: PathBuf,
    pub result_transcripts_paths: PathBuf,
    pub result_gene_clusters: PathBuf,
    pub result_bgc_statistics: PathBuf,
    pub result_domain_graph: PathBuf,
    pub result_sewage_lineages: PathBuf,
    pub misc_dir: PathBuf,
    pub assembled_contigs: PathBuf,
    pub assembled_scaffolds: PathBuf,
}

impl SpadesOutputFiles {
    pub fn new(options: &WorkflowOptions) -> Self {
        let output = &options.output_dir;
        let (contigs, scaffolds, scaffold_paths) = if options.hmm_mode() {
            (
                SECONDARY_CONTIGS_NAME,
                SECONDARY_SCAFFOLDS_NAME,
                SECONDARY_SCAFFOLDS_PATHS,
            )
        } else {
            (CONTIGS_NAME, SCAFFOLDS_NAME, SCAFFOLDS_PATHS)
        };
        let misc_dir = output.join("misc");
        Self {
            result_contigs: output.join(contigs),
            result_scaffolds: output.join(scaffolds),
            result_graph: output.join(ASSEMBLY_GRAPH_NAME),
            result_graph_gfa: output.join(ASSEMBLY_GRAPH_NAME_GFA),
            result_contigs_paths: output.join(CONTIGS_PATHS),
            result_scaffolds_paths: output.join(scaffold_paths),
            result_transcripts: output.join(TRANSCRIPTS_NAME),
            result_transcripts_paths: output.join(TRANSCRIPTS_PATHS),
            result_gene_clusters: output.join(SCAFFOLDS_NAME),
            result_bgc_statistics: output.join(BGC_STATS_NAME),
            result_domain_graph: output.join(DOMAIN_GRAPH_NAME),
            result_sewage_lineages: output.join(SEWAGE_LINEAGES),
            assembled_contigs: misc_dir.join("assembled_contigs.fasta"),
            assembled_scaffolds: misc_dir.join("assembled_scaffolds.fasta"),
            misc_dir,
        }
    }
}

#[derive(Clone, Debug)]
pub struct OutputFile {
    pub output_file: PathBuf,
    pub tmp_file: PathBuf,
}

pub struct SpadesCopyFileStage {
    pub latest: PathBuf,
    pub output: Vec<OutputFile>,
    pub del_after: [PathBuf; 2],
}

impl SpadesCopyFileStage {
    pub fn new(
        latest: PathBuf,
        options: &WorkflowOptions,
        paths: &SpadesOutputFiles,
        assembly_tmp: &Path,
    ) -> Self {
        let rna = options.mode.is_rna();
        let rr = !rna && !options.assembly.disable_rr.unwrap_or_default();
        let hmm = options.hmm_mode();
        let out = &options.output_dir;
        let mut output: Vec<_> = [
            (true, out.join("before_rr.fasta"), "before_rr.fasta"),
            (
                true,
                out.join("assembly_graph_after_simplification.gfa"),
                "assembly_graph_after_simplification.gfa",
            ),
            (rna, paths.result_transcripts.clone(), "transcripts.fasta"),
            (
                rna,
                paths.result_transcripts_paths.clone(),
                "transcripts.paths",
            ),
            (!rna, paths.result_contigs.clone(), "final_contigs.fasta"),
            (
                !rna,
                out.join("first_pe_contigs.fasta"),
                "first_pe_contigs.fasta",
            ),
            (!rna, out.join("strain_graph.gfa"), "strain_graph.gfa"),
            (rr, paths.result_scaffolds.clone(), "scaffolds.fasta"),
            (rr, paths.result_scaffolds_paths.clone(), "scaffolds.paths"),
            (
                true,
                paths.result_graph_gfa.clone(),
                "assembly_graph_with_scaffolds.gfa",
            ),
            (true, paths.result_graph.clone(), "assembly_graph.fastg"),
            (
                !rna,
                paths.result_contigs_paths.clone(),
                "final_contigs.paths",
            ),
            (
                hmm,
                paths.result_gene_clusters.clone(),
                "gene_clusters.fasta",
            ),
            (
                hmm,
                paths.result_bgc_statistics.clone(),
                "hmm_statistics.txt",
            ),
            (hmm, paths.result_domain_graph.clone(), "domain_graph.dot"),
            (
                options.mode.is_sewage(),
                paths.result_sewage_lineages.clone(),
                "lineages.csv",
            ),
        ]
        .into_iter()
        .filter(|(copy, _, _)| *copy)
        .map(|(_, output_file, tmp_file)| OutputFile {
            output_file,
            tmp_file: latest.join(tmp_file),
        })
        .collect();

        if rna {
            output.extend(FILTERING_TYPES.iter().map(|filter| OutputFile {
                output_file: out.join(format!("{filter}_filtered_{TRANSCRIPTS_NAME}")),
                tmp_file: latest.join(format!("{filter}_filtered_final_paths.fasta")),
            }));
        }
        Self {
            latest,
            output,
            del_after: [out.join(".bin_reads"), assembly_tmp.to_owned()],
        }
    }

    pub fn copy_files(&self) -> io::Result<()> {
        copy_files::main(
            self.output
                .iter()
                .map(|file| (file.tmp_file.as_path(), file.output_file.as_path())),
        )
    }
}

pub struct AssemblyIteration {
    pub stage: IterationStage,
    pub latest: Option<PathBuf>,
    pub output_dir: PathBuf,
}

pub struct SpadesStage {
    pub dataset_info: PathBuf,
    pub output_files: SpadesOutputFiles,
    pub used_k: Vec<u8>,
    pub iterations: Vec<AssemblyIteration>,
    pub latest: PathBuf,
    pub copy: SpadesCopyFileStage,
    pub plasmid_glue: bool,
    reads_yaml: PathBuf,
    reference: Option<PathBuf>,
}

impl SpadesStage {
    pub fn new(
        options: &WorkflowOptions,
        libraries: &[InputLibrary],
        input_dataset: &Path,
        corrected_dataset: Option<&Path>,
        assembly_tmp: &Path,
    ) -> io::Result<Self> {
        Self::new_with_log(
            options,
            libraries,
            input_dataset,
            corrected_dataset,
            assembly_tmp,
            &mut io::stderr().lock(),
        )
    }

    pub(crate) fn new_with_log(
        options: &WorkflowOptions,
        libraries: &[InputLibrary],
        input_dataset: &Path,
        corrected_dataset: Option<&Path>,
        assembly_tmp: &Path,
        log: &mut dyn Write,
    ) -> io::Result<Self> {
        let used_k = generate_k_with_log(options, libraries, log)?;
        let mut prev_k = None;
        let mut iterations = Vec::with_capacity(used_k.len());
        let mut latest = None;
        for (i, &k) in used_k.iter().enumerate() {
            let output_dir = options.output_dir.join(format!("K{k}"));
            let stage = IterationStage {
                k,
                previous_k: prev_k,
                last_one: i + 1 == used_k.len(),
            };
            iterations.push(AssemblyIteration {
                stage,
                latest,
                output_dir: output_dir.clone(),
            });
            latest = Some(output_dir);
            prev_k = Some(k);
        }
        let latest = latest.expect("generate_k returns at least one k-mer size");
        let output_files = SpadesOutputFiles::new(options);
        let copy = SpadesCopyFileStage::new(latest.clone(), options, &output_files, assembly_tmp);
        let reference = options
            .execution
            .developer_mode
            .unwrap_or_default()
            .then(|| options.assembly.reference.clone())
            .flatten();
        Ok(Self {
            dataset_info: options.output_dir.join("dataset.info"),
            output_files,
            used_k,
            iterations,
            latest,
            copy,
            plasmid_glue: options.mode.is_plasmid() && options.mode.is_meta(),
            reads_yaml: corrected_dataset.unwrap_or(input_dataset).to_owned(),
            reference,
        })
    }

    pub fn prepare(&self) -> io::Result<()> {
        let reads = info_path(&self.reads_yaml)?;
        let reference = self.reference.as_deref().map(info_path).transpose()?;
        fs::create_dir_all(&self.output_files.misc_dir)?;
        let mut writer = BufWriter::new(File::create(&self.dataset_info)?);
        writeln!(writer, "reads\t{reads}")?;
        if let Some(reference) = reference {
            writeln!(writer, "reference_genome\t{reference}")?;
        }
        writer.flush()
    }

    pub fn glue_plasmids(&self) -> io::Result<()> {
        if self.plasmid_glue {
            plasmid_glue::main(&self.latest)?;
        }
        Ok(())
    }
}
