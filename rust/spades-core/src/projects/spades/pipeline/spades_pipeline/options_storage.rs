// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fmt, fs,
    path::{Path, PathBuf},
    str::FromStr,
};

use crate::common::{
    library::library_fwd::{LibraryOrientation, LibraryType},
    pipeline::stage::Checkpoints,
};

pub const MAX_LIBS_NUMBER: u32 = 9;
pub const MIN_K: u8 = 1;
pub const MAX_K: u8 = 127;
pub const RNA_MIN_K: u8 = 29;
pub const RNA_MAX_LOWER_K: u8 = 55;
pub const RNA_VIRAL_MAX_LOWER_K: u8 = 45;
pub const THRESHOLD_FOR_BREAKING_SCAFFOLDS: usize = 3;
pub const THRESHOLD_FOR_BREAKING_ADDITIONAL_CONTIGS: usize = 10;
pub const GAP_CLOSER_ENABLE_MIN_K: u8 = 55;
pub const SCC_K: u8 = 21;

pub const DEFAULT_THREADS: usize = 16;
pub const DEFAULT_MEMORY_GIB: usize = 250;
pub const K_MERS_RNA: &[u8] = &[33, 49];
pub const K_MERS_SHORT: &[u8] = &[21, 33, 55];
pub const K_MERS_150: &[u8] = &[21, 33, 55, 77];
pub const K_MERS_250: &[u8] = &[21, 33, 55, 77, 99, 127];
pub const K_MERS_PLASMID_100: &[u8] = K_MERS_150;
pub const K_MERS_PLASMID_LONG: &[u8] = K_MERS_250;
pub const DEFAULT_CORRECTION_ITERATIONS: usize = 1;
pub const TMP_DIR: &str = "tmp";

pub const CONTIGS_NAME: &str = "contigs.fasta";
pub const SCAFFOLDS_NAME: &str = "scaffolds.fasta";
pub const SECONDARY_SCAFFOLDS_NAME: &str = "raw_scaffolds.fasta";
pub const ASSEMBLY_GRAPH_NAME: &str = "assembly_graph.fastg";
pub const ASSEMBLY_GRAPH_NAME_GFA: &str = "assembly_graph_with_scaffolds.gfa";
pub const CONTIGS_PATHS: &str = "contigs.paths";
pub const SECONDARY_CONTIGS_NAME: &str = "raw_contigs.fasta";
pub const SCAFFOLDS_PATHS: &str = "scaffolds.paths";
pub const SECONDARY_SCAFFOLDS_PATHS: &str = "raw_scaffolds.paths";
pub const TRANSCRIPTS_NAME: &str = "transcripts.fasta";
pub const TRANSCRIPTS_PATHS: &str = "transcripts.paths";
pub const FILTERING_TYPES: &[&str] = &["hard", "soft"];
pub const BGC_STATS_NAME: &str = "hmm_statistics.txt";
pub const GENE_CLUSTERS_NAME: &str = "gene_clusters.fasta";
pub const DOMAIN_GRAPH_NAME: &str = "domain_graph.dot";
pub const SEWAGE_LINEAGES: &str = "lineages.csv";

pub const PIPELINE_STATE_DIR: &str = "pipeline_state";
pub const BIOSYNTHETICSPADES_HMMS: &str = "biosynthetic_spades_hmms";
pub const CORONASPADES_HMMS: &str = "coronaspades_hmms";
pub const BASE_STAGE: &str = "read_conversion";

pub const READS_TYPES_USED_IN_CONSTRUCTION: &[LibraryType] = &[
    LibraryType::PairedEnd,
    LibraryType::SingleReads,
    LibraryType::HqMatePairs,
];
pub const READS_TYPES_USED_IN_RNA_SEQ: &[LibraryType] = &[
    LibraryType::PairedEnd,
    LibraryType::SingleReads,
    LibraryType::TrustedContigs,
    LibraryType::UntrustedContigs,
    LibraryType::PacBioReads,
    LibraryType::NanoporeReads,
    LibraryType::FlRnaReads,
];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum WorkflowMode {
    #[default]
    Standard,
    Isolate,
    SingleCell,
    LargeGenome,
    Meta,
    Rna,
    Plasmid,
    MetaPlasmid,
    MetaViral,
    RnaViral,
    Biosynthetic,
    Corona,
    Sewage,
    CoronaSewage,
}

impl WorkflowMode {
    pub fn is_meta(self) -> bool {
        matches!(
            self,
            Self::Meta
                | Self::MetaPlasmid
                | Self::MetaViral
                | Self::RnaViral
                | Self::Biosynthetic
                | Self::Corona
                | Self::CoronaSewage
        )
    }

    pub fn is_plasmid(self) -> bool {
        matches!(self, Self::Plasmid | Self::MetaPlasmid | Self::MetaViral)
    }

    pub fn is_rna_viral(self) -> bool {
        matches!(self, Self::RnaViral | Self::Corona | Self::CoronaSewage)
    }

    pub fn is_rna(self) -> bool {
        self == Self::Rna
    }

    pub fn is_sewage(self) -> bool {
        matches!(self, Self::Sewage | Self::CoronaSewage)
    }

    pub fn bundled_hmms(self) -> Option<&'static str> {
        match self {
            Self::Biosynthetic => Some(BIOSYNTHETICSPADES_HMMS),
            Self::Corona | Self::CoronaSewage => Some(CORONASPADES_HMMS),
            _ => None,
        }
    }

    /// INFO overlays in the order used by the SPAdes launcher.
    pub fn config_overlays(self) -> &'static [&'static str] {
        match self {
            Self::Standard => &[],
            Self::Isolate => &["isolate_mode.info"],
            Self::SingleCell => &["mda_mode.info"],
            Self::LargeGenome => &["large_genome_mode.info"],
            Self::Meta | Self::Biosynthetic => &["mda_mode.info", "meta_mode.info"],
            Self::Rna => &["mda_mode.info", "rna_mode.info"],
            Self::Plasmid => &["plasmid_mode.info"],
            Self::MetaPlasmid => &[
                "mda_mode.info",
                "meta_mode.info",
                "plasmid_mode.info",
                "metaplasmid_mode.info",
            ],
            Self::MetaViral => &[
                "mda_mode.info",
                "meta_mode.info",
                "plasmid_mode.info",
                "metaviral_mode.info",
            ],
            Self::RnaViral | Self::Corona => {
                &["mda_mode.info", "meta_mode.info", "rnaviral_mode.info"]
            }
            Self::Sewage => &["sewage_mode.info"],
            Self::CoronaSewage => &[
                "mda_mode.info",
                "meta_mode.info",
                "rnaviral_mode.info",
                "sewage_mode.info",
            ],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadFormat {
    Fastq,
    FastqGzip,
    Fasta,
    FastaGzip,
    Bam,
    Sra,
    Gfa,
}

impl ReadFormat {
    pub fn from_extension(extension: &str) -> Option<Self> {
        match extension {
            "fq" | "fastq" => Some(Self::Fastq),
            "fq.gz" | "fastq.gz" => Some(Self::FastqGzip),
            "fa" | "fasta" => Some(Self::Fasta),
            "fa.gz" | "fasta.gz" => Some(Self::FastaGzip),
            "bam" => Some(Self::Bam),
            "sra" => Some(Self::Sra),
            "gfa" => Some(Self::Gfa),
            _ => None,
        }
    }

    pub fn from_path(path: &Path) -> Option<Self> {
        let path = path.file_name()?.to_str()?.to_ascii_lowercase();
        let (_, ext) = path.rsplit_once('.')?;
        if ext != "gz" {
            return Self::from_extension(ext);
        }
        let mut stem = path.strip_suffix(".gz")?.rsplit('.');
        let ext = stem.next()?;
        let ordinary = Self::from_extension(ext).and_then(Self::gzipped);
        ordinary.or_else(|| Self::from_extension(stem.next()?).and_then(Self::gzipped))
    }

    fn gzipped(self) -> Option<Self> {
        match self {
            Self::Fastq => Some(Self::FastqGzip),
            Self::Fasta => Some(Self::FastaGzip),
            _ => None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InputFile {
    pub path: PathBuf,
    /// Explicit format from a legacy prefix such as `fastq:reads`.
    pub format: Option<ReadFormat>,
}

impl InputFile {
    pub fn effective_format(&self) -> Option<ReadFormat> {
        self.format.or_else(|| ReadFormat::from_path(&self.path))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InputLibrary {
    pub kind: LibraryType,
    pub number: u32,
    pub orientation: LibraryOrientation,
    pub left: Vec<InputFile>,
    pub right: Vec<InputFile>,
    pub interlaced: Vec<InputFile>,
    pub merged: Vec<InputFile>,
    pub single: Vec<InputFile>,
    pub aux: Vec<InputFile>,
}

impl InputLibrary {
    pub fn new(kind: LibraryType, number: u32) -> Self {
        Self {
            kind,
            number,
            orientation: LibraryOrientation::Undefined,
            left: Vec::new(),
            right: Vec::new(),
            interlaced: Vec::new(),
            merged: Vec::new(),
            single: Vec::new(),
            aux: Vec::new(),
        }
    }

    pub fn files(&self) -> impl Iterator<Item = &InputFile> {
        self.left
            .iter()
            .chain(&self.right)
            .chain(&self.interlaced)
            .chain(&self.merged)
            .chain(&self.single)
            .chain(&self.aux)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum InputData {
    Inline(Vec<InputLibrary>),
    Yaml(PathBuf),
    BundledTest { additional: Vec<InputLibrary> },
    Resume,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum PipelineSelection {
    #[default]
    All,
    CorrectionOnly,
    AssemblyOnly,
}

impl PipelineSelection {
    pub fn correct_reads(self) -> bool {
        self != Self::AssemblyOnly
    }
    pub fn assemble(self) -> bool {
        self != Self::CorrectionOnly
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum StagePoint {
    ErrorCorrection,
    Assembly,
    Iteration { k: u8, substage: Option<String> },
    MismatchCorrection,
    ScaffoldCorrection,
    TerminatePipeline,
    Last,
}

impl StagePoint {
    pub fn short_name(&self) -> String {
        match self {
            Self::ErrorCorrection => "ec".into(),
            Self::Assembly => "as".into(),
            Self::Iteration { k, .. } => format!("k{k}"),
            Self::MismatchCorrection => "mc".into(),
            Self::ScaffoldCorrection => "scc".into(),
            Self::TerminatePipeline => "tpp".into(),
            Self::Last => "last".into(),
        }
    }
}

impl fmt::Display for StagePoint {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{}", self.short_name())?;
        if let Self::Iteration {
            substage: Some(substage),
            ..
        } = self
        {
            write!(out, ":{substage}")?;
        }
        Ok(())
    }
}

impl FromStr for StagePoint {
    type Err = &'static str;

    fn from_str(raw: &str) -> Result<Self, Self::Err> {
        match raw {
            "ec" => Ok(Self::ErrorCorrection),
            "as" => Ok(Self::Assembly),
            "mc" => Ok(Self::MismatchCorrection),
            "scc" => Ok(Self::ScaffoldCorrection),
            "tpp" => Ok(Self::TerminatePipeline),
            "last" => Ok(Self::Last),
            _ => {
                let iteration = raw.strip_prefix('k').ok_or("invalid SPAdes stage")?;
                let (k, substage) = iteration
                    .split_once(':')
                    .map_or((iteration, None), |(k, stage)| (k, Some(stage)));
                if substage == Some("") {
                    return Err("empty k-mer substage");
                }
                Ok(Self::Iteration {
                    k: parse_k(k)?,
                    substage: substage.map(str::to_owned),
                })
            }
        }
    }
}

pub fn parse_k(raw: &str) -> Result<u8, &'static str> {
    let k: u8 = raw.trim().parse().map_err(|_| "invalid k-mer size")?;
    if !(MIN_K..=MAX_K).contains(&k) || k % 2 == 0 {
        return Err("k-mer sizes must be odd and between 1 and 127");
    }
    Ok(k)
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum ResumeMode {
    #[default]
    Fresh,
    Continue,
    Restart(StagePoint),
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum KmerIterations {
    #[default]
    Default,
    Auto,
    Explicit(Vec<u8>),
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum CoverageCutoff {
    #[default]
    Off,
    Auto,
    Fixed(f64),
}

impl fmt::Display for CoverageCutoff {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Auto => out.write_str("auto"),
            Self::Off => out.write_str("off"),
            Self::Fixed(value) => value.fmt(out),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhredOffset {
    Auto,
    Explicit(u8),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StrandSpecificity {
    Unstranded,
    Fr,
    Rf,
}

#[derive(Clone, Debug, Default)]
pub struct CorrectionOptions {
    pub ion_torrent: bool,
    pub phred_offset: Option<PhredOffset>,
    pub disable_gzip_output: Option<bool>,
    pub careful: Option<bool>,
    pub mismatch_correction: Option<bool>,
    pub polishing_aligner: Option<crate::projects::corrector::config_struct::PolishingAligner>,
}

#[derive(Clone, Debug, Default)]
pub struct AssemblyOptions {
    pub graph_aligner: Option<crate::common::alignment::bwa_index::GraphAligner>,
    pub disable_rr: Option<bool>,
    pub coverage_cutoff: Option<CoverageCutoff>,
    pub hidden_coverage_cutoff: Option<f64>,
    pub read_coverage_threshold: Option<u32>,
    pub strand_specificity: Option<StrandSpecificity>,
    pub gfa11: Option<bool>,
    pub frugal: Option<bool>,
    pub save_graph_pack: Option<bool>,
    pub custom_hmms: Option<PathBuf>,
    pub reference: Option<PathBuf>,
    pub series_analysis: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum GridEngine {
    #[default]
    Local,
    Slurm,
    Mpi,
    SaveYaml,
    SaveMpiSh,
}

#[derive(Clone, Debug, Default)]
pub struct GridOptions {
    pub engine: Option<GridEngine>,
    pub queue: Option<String>,
    pub nodes: Option<usize>,
    pub time: Option<String>,
    pub extra: Option<String>,
    pub wait: Option<bool>,
    pub profile: Option<bool>,
    pub coredump: Option<bool>,
}

impl GridOptions {
    pub fn engine(&self) -> GridEngine {
        self.engine.unwrap_or_default()
    }
    pub fn queue(&self) -> &str {
        self.queue.as_deref().unwrap_or("standard")
    }
    pub fn nodes(&self) -> usize {
        self.nodes.unwrap_or(2)
    }
    pub fn time(&self) -> &str {
        self.time.as_deref().unwrap_or("1:00:00")
    }
    pub fn extra(&self) -> &str {
        self.extra.as_deref().unwrap_or_default()
    }
}

#[derive(Clone, Debug, Default)]
pub struct ExecutionOptions {
    pub threads: Option<usize>,
    pub memory_gib: Option<usize>,
    pub checkpoints: Option<Checkpoints>,
    pub developer_mode: Option<bool>,
    pub stage_diagnostics: Option<bool>,
    pub time_tracer: Option<bool>,
    pub read_buffer_size: Option<usize>,
    pub only_generate_config: Option<bool>,
    pub no_clear_after: Option<bool>,
    pub configs_dir: Option<PathBuf>,
    pub grid: GridOptions,
}

impl ExecutionOptions {
    pub fn threads(&self) -> usize {
        self.threads.unwrap_or(DEFAULT_THREADS)
    }

    pub fn memory_gib(&self) -> usize {
        self.memory_gib.unwrap_or_else(default_memory_gib)
    }

    pub fn checkpoints(&self) -> Checkpoints {
        self.checkpoints.clone().unwrap_or_default()
    }
}

fn default_memory_gib() -> usize {
    fs::read_to_string("/proc/meminfo")
        .ok()
        .and_then(|info| {
            info.lines()
                .find_map(|line| line.strip_prefix("MemTotal:"))
                .and_then(|line| line.split_whitespace().next()?.parse::<usize>().ok())
        })
        .map_or(DEFAULT_MEMORY_GIB, |kib| {
            (kib / (1024 * 1024)).min(DEFAULT_MEMORY_GIB)
        })
}

#[derive(Clone, Debug)]
pub struct WorkflowOptions {
    pub mode: WorkflowMode,
    pub input: InputData,
    pub stages: PipelineSelection,
    pub resume: ResumeMode,
    pub stop_after: Option<StagePoint>,
    pub k_mers: KmerIterations,
    pub correction: CorrectionOptions,
    pub assembly: AssemblyOptions,
    pub execution: ExecutionOptions,
    pub output_dir: PathBuf,
    pub tmp_dir: Option<PathBuf>,
    pub test_mode: bool,
}

impl WorkflowOptions {
    pub fn tmp_dir(&self) -> PathBuf {
        self.tmp_dir
            .clone()
            .unwrap_or_else(|| self.output_dir.join(TMP_DIR))
    }

    pub fn auto_k_allowed(&self) -> bool {
        !matches!(self.k_mers, KmerIterations::Explicit(_))
            && self.mode != WorkflowMode::SingleCell
            && !self.correction.ion_torrent
            && (!self.mode.is_meta() || self.mode.is_plasmid())
    }

    pub fn hmm_mode(&self) -> bool {
        self.assembly.custom_hmms.is_some() || self.mode.bundled_hmms().is_some()
    }

    pub fn checkpoint_path(&self, stage_number: usize, stage_name: &str) -> PathBuf {
        self.output_dir
            .join(PIPELINE_STATE_DIR)
            .join(format!("stage_{stage_number}_{stage_name}"))
    }
}
