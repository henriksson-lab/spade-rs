// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::HashSet,
    ffi::{OsStr, OsString},
    path::{self, Component, Path, PathBuf},
};

use clap::{
    Arg, ArgAction, ArgMatches, Command, error::ErrorKind, parser::ValueSource, value_parser,
};
use spades_core::projects::corrector::config_struct::PolishingAligner;
use spades_core::{
    common::{
        alignment::bwa_index::GraphAligner,
        library::library_fwd::{LibraryOrientation, LibraryType},
        pipeline::stage::Checkpoints,
        utils::logger::error_codes::ErrorCodes,
    },
    projects::spades::pipeline::spades_pipeline::options_storage::{
        AssemblyOptions, CorrectionOptions, CoverageCutoff, ExecutionOptions, GridEngine,
        GridOptions, InputData, InputFile, InputLibrary, KmerIterations, MAX_LIBS_NUMBER,
        PhredOffset, PipelineSelection, READS_TYPES_USED_IN_CONSTRUCTION,
        READS_TYPES_USED_IN_RNA_SEQ, ReadFormat, ResumeMode, StagePoint, StrandSpecificity,
        WorkflowMode, WorkflowOptions, parse_k,
    },
};

pub(crate) const VERSION: &str = include_str!("../../../spades/VERSION");
const MODES: [(&str, WorkflowMode); 12] = [
    ("isolate", WorkflowMode::Isolate),
    ("sc", WorkflowMode::SingleCell),
    ("large-genome", WorkflowMode::LargeGenome),
    ("meta", WorkflowMode::Meta),
    ("rna", WorkflowMode::Rna),
    ("plasmid", WorkflowMode::Plasmid),
    ("metaplasmid", WorkflowMode::MetaPlasmid),
    ("metaviral", WorkflowMode::MetaViral),
    ("rnaviral", WorkflowMode::RnaViral),
    ("bio", WorkflowMode::Biosynthetic),
    ("corona", WorkflowMode::Corona),
    ("sewage", WorkflowMode::Sewage),
];

const SHORT_LIBRARIES: [(&str, LibraryType); 3] = [
    ("pe", LibraryType::PairedEnd),
    ("mp", LibraryType::MatePairs),
    ("hqmp", LibraryType::HqMatePairs),
];

const OTHER_LIBRARIES: [(&str, LibraryType, &str); 7] = [
    ("sanger", LibraryType::SangerReads, "Sanger reads"),
    ("pacbio", LibraryType::PacBioReads, "PacBio reads"),
    ("nanopore", LibraryType::NanoporeReads, "Nanopore reads"),
    (
        "trusted-contigs",
        LibraryType::TrustedContigs,
        "Trusted contigs",
    ),
    (
        "untrusted-contigs",
        LibraryType::UntrustedContigs,
        "Untrusted contigs",
    ),
    ("fl-rna", LibraryType::FlRnaReads, "Full-length RNA reads"),
    (
        "assembly-graph",
        LibraryType::AssemblyGraph,
        "Assembly graph in GFA format",
    ),
];

#[derive(Clone, Copy)]
enum InputField {
    Left,
    Right,
    Interlaced,
    Merged,
    Single,
    Orientation,
}

const PAIRED_FIELDS: [(&str, InputField, &str); 6] = [
    ("1", InputField::Left, "Forward reads"),
    ("2", InputField::Right, "Reverse reads"),
    ("12", InputField::Interlaced, "Interlaced reads"),
    ("s", InputField::Single, "Unpaired reads"),
    ("m", InputField::Merged, "Merged reads"),
    ("or", InputField::Orientation, "Read orientation"),
];

const SIMPLE_READ_ARGS: [(&str, Option<char>, InputField, &str); 5] = [
    (
        "left",
        Some('1'),
        InputField::Left,
        "Forward paired-end reads",
    ),
    (
        "right",
        Some('2'),
        InputField::Right,
        "Reverse paired-end reads",
    ),
    (
        "12",
        None,
        InputField::Interlaced,
        "Interlaced paired-end reads",
    ),
    (
        "single-old",
        Some('s'),
        InputField::Single,
        "Unpaired reads",
    ),
    (
        "merged",
        None,
        InputField::Merged,
        "Merged paired-end reads",
    ),
];

fn flag(id: &'static str, help: &'static str) -> Arg {
    Arg::new(id).long(id).action(ArgAction::Count).help(help)
}

fn value(id: &'static str, name: &'static str, help: &'static str) -> Arg {
    Arg::new(id)
        .long(id)
        .value_name(name)
        .help(help)
        .action(ArgAction::Append)
}

fn integer(id: &'static str, help: &'static str) -> Arg {
    value(id, "N", help).value_parser(value_parser!(usize))
}

fn path_option(id: &'static str, name: &'static str, help: &'static str) -> Arg {
    value(id, name, help).value_parser(value_parser!(PathBuf))
}

fn toggle(
    command: Command,
    id: &'static str,
    help: &'static str,
    hidden: bool,
    restored: bool,
) -> Command {
    let inverted = format!("{id}:false");
    let active = flag(id, help).hide(hidden);
    let active = if restored {
        active
    } else {
        active.conflicts_with(inverted.clone())
    };
    command.arg(active).arg(
        Arg::new(inverted.clone())
            .long(inverted)
            .action(ArgAction::Count)
            .hide(true),
    )
}

/// The declarative command can be used to display help and export completions.
pub fn command() -> Command {
    crate::tools::add_subcommands(make_command(false, false))
}

fn make_command(show_hidden: bool, restored: bool) -> Command {
    let trace = flag("trace-time", "Record assembly timings").hide(!show_hidden);
    let trace = if restored {
        trace
    } else {
        trace.conflicts_with_all(["debug", "debug:false"])
    };
    let cmd = Command::new("spades")
        .version(VERSION.trim())
        .disable_version_flag(true)
        .about("SPAdes genome assembler")
        .override_usage("spades [OPTIONS] -o <DIR>\n       spades <COMMAND> [ARGS]")
        .disable_help_subcommand(true)
        .arg(
            Arg::new("version")
                .short('v')
                .short_alias('V')
                .long("version")
                .action(ArgAction::Version)
                .help("Print version"),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .value_name("DIR")
                .value_parser(value_parser!(PathBuf))
                .help("Directory for assembly results"),
        )
        .arg(flag("isolate", "Assemble high-coverage isolate reads"))
        .arg(flag("sc", "Assemble MDA single-cell reads"))
        .arg(flag("meta", "Assemble a metagenome"))
        .arg(flag("rna", "Assemble RNA-Seq reads"))
        .arg(flag("plasmid", "Assemble plasmids"))
        .arg(flag(
            "metaplasmid",
            "Assemble plasmids from metagenomic reads",
        ))
        .arg(flag("metaviral", "Assemble viruses from metagenomic reads"))
        .arg(flag("rnaviral", "Assemble RNA viruses"))
        .arg(flag("bio", "Assemble biosynthetic gene clusters"))
        .arg(flag("corona", "Assemble coronaviruses"))
        .arg(flag("sewage", "Estimate lineage abundances in wastewater"))
        .arg(flag("iontorrent", "Correct Ion Torrent reads"))
        .arg(flag("test", "Run on the bundled test dataset"))
        .arg(path_option("dataset", "YAML", "Dataset description"))
        .arg(
            value("ss", "ORIENTATION", "Strand specificity for RNA-Seq reads")
                .value_parser(["fr", "rf"]),
        )
        .arg(flag("ss-fr", "Forward stranded RNA-Seq reads").hide(true))
        .arg(flag("ss-rf", "Reverse stranded RNA-Seq reads").hide(true))
        .arg(flag("only-error-correction", "Run read correction only"))
        .arg(flag(
            "only-assembler",
            "Assemble reads without error correction",
        ))
        .arg(value(
            "checkpoints",
            "POLICY",
            "Save checkpoints (none, last, all, or a stage ID)",
        ))
        .arg(flag("continue", "Continue from the last checkpoint"))
        .arg(value(
            "restart-from",
            "STAGE",
            "Restart from a stage with updated options",
        ))
        .arg(integer("threads", "Maximum threads (default 16)").short('t'))
        .arg(integer("memory", "RAM limit in GiB (default up to 250)").short('m'))
        .arg(path_option(
            "tmp-dir",
            "DIR",
            "Temporary files directory (default output directory/tmp)",
        ))
        .arg(
            Arg::new("k")
                .short('k')
                .value_name("K")
                .action(ArgAction::Append)
                .num_args(1..)
                .help("Odd k-mer sizes, separated by commas or spaces, or auto"),
        )
        .arg(value(
            "cov-cutoff",
            "COVERAGE",
            "Coverage cutoff: off, auto, or a positive number",
        ))
        .arg(value(
            "phred-offset",
            "OFFSET",
            "Input FASTQ quality offset (33, 64, or auto)",
        ))
        .arg(path_option(
            "custom-hmms",
            "PATH",
            "HMM profile file or directory",
        ))
        .arg(trace)
        .arg(value("stop-after", "STAGE", "Stop after completing this stage").hide(!show_hidden))
        .arg(path_option("reference", "FASTA", "Reference for debug analysis").hide(!show_hidden))
        .arg(
            path_option(
                "series-analysis",
                "FILE",
                "Metagenomic series configuration",
            )
            .hide(!show_hidden),
        )
        .arg(
            path_option(
                "configs-dir",
                "DIR",
                "Override the template configuration directory",
            )
            .hide(!show_hidden),
        )
        .arg(
            integer(
                "read-buffer-size",
                "Read buffer size during graph construction",
            )
            .hide(!show_hidden),
        )
        .arg(flag("large-genome", "Enable optimizations for large genomes").hide(!show_hidden))
        .arg(flag("save-gp", "Save the graph pack before repeat resolution").hide(!show_hidden))
        .arg(
            value(
                "hidden-cov-cutoff",
                "COVERAGE",
                "Base coverage for simplification",
            )
            .hide(!show_hidden),
        )
        .arg(
            value("read-cov-threshold", "N", "Minimum median read coverage")
                .value_parser(value_parser!(u32))
                .hide(!show_hidden),
        )
        .arg(
            flag(
                "only-generate-config",
                "Generate configuration and shell commands",
            )
            .hide(!show_hidden),
        )
        .arg(flag("no-clear-after", "Keep temporary files after the run").hide(!show_hidden))
        .arg(flag("help-hidden", "Show help with advanced developer options").hide(!show_hidden))
        .arg(
            value(
                "grid-engine",
                "ENGINE",
                "Execution backend (local, mpi, slurm, save_yaml, or save_mpi_sh)",
            )
            .value_parser(["local", "mpi", "slurm", "save_yaml", "save_mpi_sh"]),
        )
        .arg(value(
            "grid-queue",
            "QUEUE",
            "Grid queue (default standard)",
        ))
        .arg(integer(
            "grid-nnodes",
            "Number of MPI ranks or grid nodes (default 2)",
        ))
        .arg(flag("grid-wait", "Wait for submitted grid jobs"))
        .arg(value(
            "grid-extra",
            "OPTIONS",
            "Extra execution backend options",
        ))
        .arg(value(
            "grid-time",
            "DURATION",
            "Grid time limit (default 1:00:00)",
        ))
        .arg(flag("grid-profile", "Profile MPI processes").hide(!show_hidden))
        .arg(flag("grid-coredump", "Enable MPI core dumps").hide(!show_hidden))
        .arg(
            Arg::new("polishing-aligner")
                .long("polishing-aligner")
                .value_parser(["bwa", "bwa-mem2", "minibwa"])
                .help(format!(
                    "Aligner for post-assembly mismatch correction (default: {})",
                    PolishingAligner::default().as_str(),
                )),
        )
        .arg(
            Arg::new("graph-aligner")
                .long("graph-aligner")
                .value_parser(["minibwa", "bwa"])
                .help(format!(
                    "Aligner for BWA-based graph mapping (default: {})",
                    GraphAligner::default().as_str(),
                )),
        );

    let cmd = toggle(
        cmd,
        "careful",
        "Correct mismatches and short indels",
        false,
        restored,
    );
    let cmd = toggle(
        cmd,
        "disable-gzip-output",
        "Write uncompressed corrected reads",
        false,
        restored,
    );
    let cmd = toggle(
        cmd,
        "disable-rr",
        "Disable repeat resolution",
        false,
        restored,
    );
    let cmd = toggle(cmd, "gfa11", "Write GFA 1.1", false, restored);
    let cmd = toggle(
        cmd,
        "frugal",
        "Use less memory during assembly",
        false,
        restored,
    );
    let cmd = toggle(
        cmd,
        "debug",
        "Enable developer diagnostics",
        !show_hidden,
        restored,
    );
    let cmd = toggle(
        cmd,
        "stage-diagnostics",
        "Log assembly stage summaries and path diagnostics",
        false,
        restored,
    );
    let cmd = toggle(
        cmd,
        "mismatch-correction",
        "Correct mismatches and short indels",
        !show_hidden,
        restored,
    );
    input_args(cmd)
}

fn input_args(mut command: Command) -> Command {
    for (name, short, _, help) in SIMPLE_READ_ARGS {
        let arg = Arg::new(name)
            .action(ArgAction::Append)
            .value_parser(value_parser!(OsString))
            .value_name("FILE")
            .help(help)
            .help_heading("Input reads");
        command = command.arg(if let Some(short) = short {
            arg.short(short)
        } else {
            arg.long(name)
        });
    }
    for (name, _, help) in OTHER_LIBRARIES {
        command = command.arg(
            value(name, "FILE", help)
                .value_parser(value_parser!(OsString))
                .help_heading("Input reads"),
        );
    }
    command = command.arg(numbered_input_arg(
        "s".to_owned(),
        InputField::Single,
        "Unpaired reads by library",
    ));
    for (prefix, kind) in SHORT_LIBRARIES {
        for (suffix, field, help) in PAIRED_FIELDS {
            if suffix == "m" && kind != LibraryType::PairedEnd {
                continue;
            }
            let name = format!("{prefix}-{suffix}");
            command = command.arg(numbered_input_arg(name, field, help));
        }
    }

    for number in 1..=MAX_LIBS_NUMBER {
        command = command.arg(legacy_input_arg(format!("s{number}")));
        for (prefix, kind) in SHORT_LIBRARIES {
            for (suffix, field, _) in PAIRED_FIELDS {
                match field {
                    InputField::Orientation => {
                        for orientation in ["fr", "rf", "ff"] {
                            let name = format!("{prefix}{number}-{orientation}");
                            command = command.arg(
                                Arg::new(name.clone())
                                    .long(name)
                                    .action(ArgAction::Count)
                                    .hide(true),
                            );
                        }
                    }
                    InputField::Merged if kind != LibraryType::PairedEnd => {}
                    _ => {
                        command =
                            command.arg(legacy_input_arg(format!("{prefix}{number}-{suffix}")))
                    }
                }
            }
        }
    }
    command
}

fn numbered_input_arg(name: String, field: InputField, help: &'static str) -> Arg {
    let value = if matches!(field, InputField::Orientation) {
        "ORIENTATION"
    } else {
        "FILE"
    };
    Arg::new(name.clone())
        .long(name)
        .action(ArgAction::Append)
        .num_args(2)
        .value_names(["LIBRARY", value])
        .value_parser(value_parser!(OsString))
        .help(help)
        .help_heading("Input reads")
}

fn legacy_input_arg(name: String) -> Arg {
    Arg::new(name.clone())
        .long(name)
        .action(ArgAction::Append)
        .value_parser(value_parser!(OsString))
        .hide(true)
}

#[derive(Debug)]
pub struct ParseError {
    error: clap::Error,
    exit_code: u8,
}

impl ParseError {
    pub fn exit_code(&self) -> u8 {
        self.exit_code
    }

    pub fn print(&self) -> std::io::Result<()> {
        self.error.print()
    }
}

impl std::fmt::Display for ParseError {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.error, out)
    }
}

impl std::error::Error for ParseError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.error)
    }
}

impl From<clap::Error> for ParseError {
    fn from(error: clap::Error) -> Self {
        Self {
            exit_code: error.exit_code() as u8,
            error,
        }
    }
}

impl From<ParseError> for clap::Error {
    fn from(error: ParseError) -> Self {
        error.error
    }
}

pub(crate) type ParseResult<T> = Result<T, ParseError>;

pub fn parse_from(
    args: impl IntoIterator<Item = impl Into<OsString>>,
) -> Result<WorkflowOptions, clap::Error> {
    parse_from_with_status(args).map_err(Into::into)
}

pub(crate) fn parse_from_with_status(
    args: impl IntoIterator<Item = impl Into<OsString>>,
) -> ParseResult<WorkflowOptions> {
    let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
    let help_hidden = args.iter().skip(1).any(|arg| arg == "--help-hidden");
    if args.len() <= 1 || help_hidden {
        let mut command = crate::tools::add_subcommands(make_command(help_hidden, false));
        return Err(clap::Error::raw(
            ErrorKind::DisplayHelp,
            command.render_long_help().to_string(),
        )
        .into());
    }
    let alias = args.first().and_then(|program| mode_from_program(program));
    let matches = command().try_get_matches_from(args)?;
    normalize(&matches, alias, None)
}

pub(crate) fn parse_saved_args(
    args: &[OsString],
    output_dir: &Path,
) -> ParseResult<WorkflowOptions> {
    let alias = args.first().and_then(|program| mode_from_program(program));
    let matches = make_command(false, true)
        // Older params.txt files can contain the removed debugging flag.
        .arg(flag("grid-valgrind", "").hide(true))
        .try_get_matches_from(args.iter().cloned())?;
    let options = normalize(&matches, alias, Some(output_dir))?;
    if options.resume != ResumeMode::Fresh {
        return Err(error(
            "params.txt must contain the command used to start the assembly",
        ));
    }
    Ok(options)
}

fn mode_from_program(program: &OsStr) -> Option<WorkflowMode> {
    Path::new(program)
        .file_stem()
        .and_then(OsStr::to_str)
        .and_then(launcher_mode)
}

fn launcher_mode(name: &str) -> Option<WorkflowMode> {
    match name {
        "rnaspades" => Some(WorkflowMode::Rna),
        "plasmidspades" => Some(WorkflowMode::Plasmid),
        "metaspades" => Some(WorkflowMode::Meta),
        "metaplasmidspades" => Some(WorkflowMode::MetaPlasmid),
        "metaviralspades" => Some(WorkflowMode::MetaViral),
        "rnaviralspades" => Some(WorkflowMode::RnaViral),
        "coronaspades" => Some(WorkflowMode::Corona),
        "biosyntheticspades" => Some(WorkflowMode::Biosynthetic),
        _ => None,
    }
}

fn last<T: Clone + Send + Sync + 'static>(matches: &ArgMatches, name: &str) -> Option<T> {
    matches
        .get_many::<T>(name)
        .and_then(|mut values| values.next_back())
        .cloned()
}

fn enabled(matches: &ArgMatches, name: &str) -> bool {
    matches.get_count(name) != 0
}

fn optional_flag(matches: &ArgMatches, name: &str) -> Option<bool> {
    enabled(matches, name).then_some(true)
}

fn bool_override(matches: &ArgMatches, name: &str) -> Option<bool> {
    let inverted = format!("{name}:false");
    [(name, true), (inverted.as_str(), false)]
        .into_iter()
        .filter(|&(name, _)| enabled(matches, name))
        .filter_map(|(name, value)| matches.index_of(name).map(|index| (index, value)))
        .max_by_key(|&(index, _)| index)
        .map(|(_, value)| value)
}

pub(crate) fn error(message: impl Into<String>) -> ParseError {
    error_with_status(message, ErrorCodes::InvalidParameter as u8)
}

fn error_with_status(message: impl Into<String>, exit_code: u8) -> ParseError {
    ParseError {
        error: command().error(ErrorKind::InvalidValue, message.into()),
        exit_code,
    }
}

fn output_path(matches: &ArgMatches, test: bool) -> ParseResult<PathBuf> {
    let path = matches.get_one::<PathBuf>("output");
    match (path, test) {
        (Some(_), true) => Err(error("-o and --test cannot be used together")),
        (Some(path), false) => absolute_path(path),
        (None, true) => absolute_path(Path::new("spades_test")),
        (None, false) => Err(ParseError {
            error: command().error(
                ErrorKind::MissingRequiredArgument,
                "an output directory is required (-o DIR)",
            ),
            exit_code: ErrorCodes::InvalidParameter as u8,
        }),
    }
}

fn absolute_path(input: &Path) -> ParseResult<PathBuf> {
    if input.as_os_str().is_empty() {
        return Err(error("an empty path was supplied"));
    }
    let expanded = if let Ok(subpath) = input.strip_prefix("~") {
        std::env::home_dir()
            .ok_or_else(|| error("unable to expand home directory"))?
            .join(subpath)
    } else {
        input.to_owned()
    };
    let absolute = path::absolute(expanded).map_err(|err| error(err.to_string()))?;
    let mut result = PathBuf::new();
    for component in absolute.components() {
        match component {
            Component::ParentDir => {
                result.pop();
            }
            Component::CurDir => {}
            other => result.push(other),
        }
    }
    if !result.to_str().is_some_and(str::is_ascii) {
        return Err(error(format!(
            "path contains non-ASCII characters: {}",
            input.display()
        )));
    }
    Ok(result)
}

fn explicit_path(matches: &ArgMatches, name: &str) -> ParseResult<Option<PathBuf>> {
    last::<PathBuf>(matches, name)
        .map(|path| absolute_path(&path))
        .transpose()
}

fn check_file(path: &Path) -> ParseResult<()> {
    path.is_file().then_some(()).ok_or_else(|| {
        error_with_status(
            format!("file not found: {}", path.display()),
            ErrorCodes::InputFileNotFound as u8,
        )
    })
}

fn existing_file(matches: &ArgMatches, name: &str) -> ParseResult<Option<PathBuf>> {
    let path = explicit_path(matches, name)?;
    if let Some(path) = path.as_deref() {
        check_file(path)?;
    }
    Ok(path)
}

fn workflow_mode(matches: &ArgMatches, alias: Option<WorkflowMode>) -> ParseResult<WorkflowMode> {
    let mut modes: HashSet<_> = MODES
        .into_iter()
        .filter_map(|(name, mode)| enabled(matches, name).then_some(mode))
        .collect();
    modes.extend(alias);
    use WorkflowMode::*;
    for (child, inherited) in [
        (Corona, &[Meta, RnaViral][..]),
        (RnaViral, &[Meta][..]),
        (Biosynthetic, &[Meta][..]),
        (MetaViral, &[Meta, Plasmid][..]),
        (MetaPlasmid, &[Meta, Plasmid][..]),
    ] {
        if modes.contains(&child) {
            for mode in inherited {
                modes.remove(mode);
            }
        }
    }
    if modes.contains(&Meta) && modes.remove(&Plasmid) {
        modes.remove(&Meta);
        modes.insert(MetaPlasmid);
    }
    if modes.contains(&Corona) && modes.remove(&Sewage) {
        modes.remove(&Corona);
        modes.insert(CoronaSewage);
    }
    if modes.len() > 1 {
        return Err(error("specified mode combination is not supported"));
    }
    Ok(modes.into_iter().next().unwrap_or_default())
}

fn resume_mode(matches: &ArgMatches) -> ParseResult<ResumeMode> {
    if let Some(request) = last::<String>(matches, "restart-from") {
        return request.parse().map(ResumeMode::Restart).map_err(error);
    }
    if enabled(matches, "continue") {
        let extra: Vec<_> = matches
            .ids()
            .map(|id| id.as_str())
            .filter(|&id| !matches!(id, "continue" | "output"))
            .filter(|&id| matches.value_source(id) == Some(ValueSource::CommandLine))
            .collect();
        if !extra.is_empty() {
            return Err(error(format!(
                "--continue only accepts -o (extra options: {})",
                extra.join(", ")
            )));
        }
        Ok(ResumeMode::Continue)
    } else {
        Ok(ResumeMode::Fresh)
    }
}

fn kmer_iterations(matches: &ArgMatches) -> ParseResult<KmerIterations> {
    let mut iterations = KmerIterations::Default;
    for values in matches.get_occurrences::<String>("k").into_iter().flatten() {
        let pieces: Vec<_> = values
            .flat_map(|value| value.strip_suffix(',').unwrap_or(value.as_str()).split(','))
            .collect();
        if pieces == ["auto"] {
            iterations = KmerIterations::Auto;
            continue;
        }
        if pieces.contains(&"auto") {
            return Err(error_with_status(
                "auto cannot be combined with explicit k-mer sizes",
                2,
            ));
        }
        // The pinned launcher validates each occurrence before replacing it.
        let sizes = pieces
            .into_iter()
            .map(parse_k)
            .collect::<Result<Vec<_>, _>>()
            .map_err(|message| error_with_status(message, 2))?;
        iterations = KmerIterations::Explicit(sizes);
    }
    Ok(iterations)
}

fn cutoff(matches: &ArgMatches, name: &str) -> ParseResult<Option<CoverageCutoff>> {
    last::<String>(matches, name)
        .map(|value| match value.as_str() {
            "off" => Ok(CoverageCutoff::Off),
            "auto" => Ok(CoverageCutoff::Auto),
            value => positive_float(value).map(CoverageCutoff::Fixed),
        })
        .transpose()
}

fn positive_float(value: &str) -> ParseResult<f64> {
    value
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite() && *value > 0.0)
        .ok_or_else(|| error_with_status(format!("expected a positive finite number: {value}"), 2))
}

fn positive_integer(matches: &ArgMatches, name: &str) -> ParseResult<Option<usize>> {
    let value = last::<usize>(matches, name);
    if value == Some(0) {
        return Err(error(format!("--{name} must be positive")));
    }
    Ok(value)
}

fn normalize(
    matches: &ArgMatches,
    alias: Option<WorkflowMode>,
    restored_dir: Option<&Path>,
) -> ParseResult<WorkflowOptions> {
    let k_mers = kmer_iterations(matches)?;
    let restored = restored_dir.is_some();
    let processed_dataset =
        restored_dir.is_some_and(|directory| directory.join("input_dataset.yaml").is_file());
    let resume = resume_mode(matches)?;
    let mode = workflow_mode(
        matches,
        if resume == ResumeMode::Fresh {
            alias
        } else {
            None
        },
    )?;
    let test_mode = enabled(matches, "test");
    let output_dir = restored_dir
        .map(Path::to_owned)
        .map_or_else(|| output_path(matches, test_mode), Ok)?;
    if resume != ResumeMode::Fresh && !output_dir.is_dir() {
        return Err(error(
            "--continue and --restart-from require an existing output directory",
        ));
    }

    let correction = correction_options(matches, restored)?;
    let assembly = assembly_options(matches)?;
    if enabled(matches, "only-error-correction") && enabled(matches, "only-assembler") {
        return Err(error(
            "--only-error-correction cannot be used with --only-assembler",
        ));
    }
    let stages = if enabled(matches, "only-error-correction") {
        PipelineSelection::CorrectionOnly
    } else if enabled(matches, "only-assembler")
        || (!correction.ion_torrent
            && (mode.is_rna() || mode.is_rna_viral() || mode == WorkflowMode::Isolate))
    {
        PipelineSelection::AssemblyOnly
    } else {
        PipelineSelection::All
    };
    validate_mode(mode, stages, &correction, &assembly)?;
    if resume == ResumeMode::Fresh {
        validate_polishing_aligner(stages, &correction)?;
    }
    let events = input_events(matches)?;
    let dataset = if processed_dataset {
        explicit_path(matches, "dataset")?
    } else {
        existing_file(matches, "dataset")?
    };
    if matches!(resume, ResumeMode::Restart(_))
        && (mode != WorkflowMode::Standard
            || !events.is_empty()
            || dataset.is_some()
            || test_mode
            || correction.ion_torrent
            || stages != PipelineSelection::All
            || assembly.strand_specificity.is_some())
    {
        return Err(error(
            "--restart-from cannot change mode, input data, stage selection or strand specificity",
        ));
    }
    let input = match (&resume, dataset) {
        (ResumeMode::Fresh, Some(dataset)) => InputData::Yaml(dataset),
        (ResumeMode::Fresh, None) => {
            let libraries = input_libraries(events, test_mode)?;
            if test_mode {
                InputData::BundledTest {
                    additional: libraries,
                }
            } else {
                if !processed_dataset {
                    validate_inline(&libraries, mode, stages, correction.ion_torrent)?;
                }
                InputData::Inline(libraries)
            }
        }
        _ => InputData::Resume,
    };
    let stop_after: Option<StagePoint> = if restored {
        None
    } else {
        last::<String>(matches, "stop-after")
            .map(|stage| stage.parse().map_err(error))
            .transpose()?
    };
    if stop_after == Some(StagePoint::Last) {
        return Err(error("--stop-after requires a specific stage"));
    }
    if resume == ResumeMode::Fresh {
        validate_stage(stop_after.as_ref(), stages, &correction)?;
    }

    let execution = execution_options(matches, assembly.reference.is_some(), restored)?;
    Ok(WorkflowOptions {
        mode,
        input,
        stages,
        resume,
        stop_after,
        k_mers,
        correction,
        assembly,
        execution,
        output_dir,
        tmp_dir: explicit_path(matches, "tmp-dir")?,
        test_mode,
    })
}

pub(crate) fn validate_stage(
    stage: Option<&StagePoint>,
    stages: PipelineSelection,
    correction: &CorrectionOptions,
) -> ParseResult<()> {
    let available = match stage {
        Some(StagePoint::ErrorCorrection) => stages.correct_reads(),
        Some(StagePoint::Assembly | StagePoint::Iteration { .. }) => stages.assemble(),
        Some(StagePoint::MismatchCorrection) => {
            stages.assemble() && correction.mismatch_correction.unwrap_or_default()
        }
        _ => true,
    };
    if !available {
        return Err(error(
            "the selected checkpoint targets a stage outside the configured pipeline",
        ));
    }
    Ok(())
}

fn correction_options(matches: &ArgMatches, restored: bool) -> ParseResult<CorrectionOptions> {
    let careful = bool_override(matches, "careful");
    let correction = bool_override(matches, "mismatch-correction");
    if !restored
        && careful
            .zip(correction)
            .is_some_and(|(careful, correction)| careful != correction)
    {
        return Err(error("--careful and --mismatch-correction disagree"));
    }
    let phred_offset = last::<String>(matches, "phred-offset")
        .map(|offset| match offset.as_str() {
            "auto" => Ok(PhredOffset::Auto),
            value => value.parse::<u8>().map(PhredOffset::Explicit).map_err(|_| {
                error_with_status(
                    "--phred-offset requires an integer from 0 to 255 or auto",
                    2,
                )
            }),
        })
        .transpose()?;
    Ok(CorrectionOptions {
        ion_torrent: enabled(matches, "iontorrent"),
        phred_offset,
        disable_gzip_output: bool_override(matches, "disable-gzip-output"),
        careful,
        polishing_aligner: last::<String>(matches, "polishing-aligner").map(|name| {
            match name.as_str() {
                "bwa" => PolishingAligner::Bwa,
                "bwa-mem2" => PolishingAligner::BwaMem2,
                "minibwa" => PolishingAligner::Minibwa,
                _ => unreachable!("polishing aligner validated by clap"),
            }
        }),
        mismatch_correction: if restored {
            correction.or(careful)
        } else {
            careful.or(correction)
        },
    })
}

fn assembly_options(matches: &ArgMatches) -> ParseResult<AssemblyOptions> {
    let strand = [
        ("ss-fr", StrandSpecificity::Fr),
        ("ss-rf", StrandSpecificity::Rf),
    ]
    .into_iter()
    .filter(|(name, _)| enabled(matches, name))
    .filter_map(|(name, strand)| matches.index_of(name).map(|index| (index, strand)))
    .chain(last::<String>(matches, "ss").and_then(|orientation| {
        let strand = if orientation == "fr" {
            StrandSpecificity::Fr
        } else {
            StrandSpecificity::Rf
        };
        matches
            .indices_of("ss")
            .and_then(|mut indices| indices.next_back())
            .map(|index| (index, strand))
    }))
    .max_by_key(|&(index, _)| index)
    .map(|(_, strand)| strand);
    Ok(AssemblyOptions {
        graph_aligner: last::<String>(matches, "graph-aligner")
            .map(|name| {
                name.parse::<GraphAligner>()
                    .map_err(|failure| error(failure.to_string()))
            })
            .transpose()?,
        disable_rr: bool_override(matches, "disable-rr"),
        coverage_cutoff: cutoff(matches, "cov-cutoff")?,
        hidden_coverage_cutoff: last::<String>(matches, "hidden-cov-cutoff")
            .map(|value| positive_float(&value))
            .transpose()?,
        read_coverage_threshold: last(matches, "read-cov-threshold"),
        strand_specificity: strand,
        gfa11: bool_override(matches, "gfa11"),
        frugal: bool_override(matches, "frugal"),
        save_graph_pack: optional_flag(matches, "save-gp"),
        custom_hmms: explicit_path(matches, "custom-hmms")?,
        reference: existing_file(matches, "reference")?,
        series_analysis: existing_file(matches, "series-analysis")?,
    })
}

fn execution_options(
    matches: &ArgMatches,
    has_reference: bool,
    restored: bool,
) -> ParseResult<ExecutionOptions> {
    let debug = bool_override(matches, "debug");
    let reference_debug = has_reference.then_some(true);
    let developer_mode = if restored {
        debug.or(reference_debug)
    } else {
        reference_debug.or(debug)
    };
    let configs_dir = explicit_path(matches, "configs-dir")?;
    if let Some(path) = &configs_dir {
        if !path.is_dir() {
            return Err(error(format!(
                "configuration directory not found: {}",
                path.display()
            )));
        }
    }
    let checkpoints = last::<String>(matches, "checkpoints").map(|policy| match policy.as_str() {
        "all" => Checkpoints::All,
        "last" => Checkpoints::Last,
        "none" => Checkpoints::None,
        _ => Checkpoints::Stage(policy),
    });
    let engine = last::<String>(matches, "grid-engine").map(|engine| match engine.as_str() {
        "mpi" => GridEngine::Mpi,
        "slurm" => GridEngine::Slurm,
        "save_yaml" => GridEngine::SaveYaml,
        "save_mpi_sh" => GridEngine::SaveMpiSh,
        _ => GridEngine::Local,
    });
    Ok(ExecutionOptions {
        threads: positive_integer(matches, "threads")?,
        memory_gib: positive_integer(matches, "memory")?,
        checkpoints,
        developer_mode,
        stage_diagnostics: bool_override(matches, "stage-diagnostics"),
        time_tracer: optional_flag(matches, "trace-time"),
        read_buffer_size: last(matches, "read-buffer-size"),
        only_generate_config: optional_flag(matches, "only-generate-config"),
        no_clear_after: developer_mode
            .filter(|&enabled| enabled)
            .or_else(|| optional_flag(matches, "no-clear-after")),
        configs_dir,
        grid: GridOptions {
            engine,
            queue: last(matches, "grid-queue"),
            nodes: positive_integer(matches, "grid-nnodes")?,
            time: last(matches, "grid-time"),
            extra: last(matches, "grid-extra"),
            wait: optional_flag(matches, "grid-wait"),
            profile: optional_flag(matches, "grid-profile"),
            coredump: optional_flag(matches, "grid-coredump"),
        },
    })
}

pub(crate) fn validate_mode(
    mode: WorkflowMode,
    stages: PipelineSelection,
    correction: &CorrectionOptions,
    assembly: &AssemblyOptions,
) -> ParseResult<()> {
    if stages == PipelineSelection::CorrectionOnly
        && (mode.is_rna() || mode.is_rna_viral() || mode == WorkflowMode::Isolate)
    {
        return Err(error(
            "--only-error-correction is incompatible with the selected assembly mode",
        ));
    }
    let mismatch = correction.mismatch_correction.unwrap_or_default()
        || correction.careful.unwrap_or_default();
    if mismatch && (mode.is_meta() || mode.is_rna() || mode == WorkflowMode::Isolate) {
        return Err(error(
            "mismatch correction is incompatible with the selected assembly mode",
        ));
    }
    if mode.is_meta()
        && assembly
            .coverage_cutoff
            .is_some_and(|cutoff| cutoff != CoverageCutoff::Off)
    {
        return Err(error(
            "--cov-cutoff is incompatible with metagenomic assembly",
        ));
    }
    Ok(())
}

pub(crate) fn validate_polishing_aligner(
    stages: PipelineSelection,
    correction: &CorrectionOptions,
) -> ParseResult<()> {
    let enabled = correction
        .mismatch_correction
        .or(correction.careful)
        .unwrap_or_default();
    if correction.polishing_aligner.is_some() && (!enabled || !stages.assemble()) {
        return Err(error(
            "--polishing-aligner requires post-assembly mismatch correction",
        ));
    }
    Ok(())
}

struct InputEvent {
    index: usize,
    kind: LibraryType,
    number: u32,
    field: InputField,
    value: OsString,
}

fn input_events(matches: &ArgMatches) -> ParseResult<Vec<InputEvent>> {
    let mut events = Vec::new();
    for (name, _, field, _) in SIMPLE_READ_ARGS {
        file_events(matches, name, LibraryType::PairedEnd, 1, field, &mut events);
    }
    for (name, kind, _) in OTHER_LIBRARIES {
        file_events(matches, name, kind, 1, InputField::Single, &mut events);
    }

    numbered_events(
        matches,
        "s",
        LibraryType::SingleReads,
        InputField::Single,
        &mut events,
    )?;
    for (prefix, kind) in SHORT_LIBRARIES {
        for (suffix, field, _) in PAIRED_FIELDS {
            if suffix == "m" && kind != LibraryType::PairedEnd {
                continue;
            }
            numbered_events(
                matches,
                &format!("{prefix}-{suffix}"),
                kind,
                field,
                &mut events,
            )?;
        }
    }

    for number in 1..=MAX_LIBS_NUMBER {
        file_events(
            matches,
            &format!("s{number}"),
            LibraryType::SingleReads,
            number,
            InputField::Single,
            &mut events,
        );
        for (prefix, kind) in SHORT_LIBRARIES {
            for (suffix, field, _) in PAIRED_FIELDS {
                match field {
                    InputField::Orientation => {
                        for value in ["fr", "rf", "ff"] {
                            let name = format!("{prefix}{number}-{value}");
                            if enabled(matches, &name) {
                                let index = matches.index_of(&name).expect("explicit orientation");
                                events.push(InputEvent {
                                    index,
                                    kind,
                                    number,
                                    field,
                                    value: value.into(),
                                });
                            }
                        }
                    }
                    InputField::Merged if kind != LibraryType::PairedEnd => {}
                    _ => file_events(
                        matches,
                        &format!("{prefix}{number}-{suffix}"),
                        kind,
                        number,
                        field,
                        &mut events,
                    ),
                }
            }
        }
    }
    events.sort_unstable_by_key(|event| event.index);
    Ok(events)
}

fn file_events(
    matches: &ArgMatches,
    name: &str,
    kind: LibraryType,
    number: u32,
    field: InputField,
    events: &mut Vec<InputEvent>,
) {
    if let Some(indices) = matches.indices_of(name) {
        let values = matches.get_many::<OsString>(name).expect("option values");
        events.extend(indices.zip(values).map(|(index, value)| InputEvent {
            index,
            kind,
            number,
            field,
            value: value.clone(),
        }));
    }
}

fn numbered_events(
    matches: &ArgMatches,
    name: &str,
    kind: LibraryType,
    field: InputField,
    events: &mut Vec<InputEvent>,
) -> ParseResult<()> {
    let Some(indices) = matches.indices_of(name) else {
        return Ok(());
    };
    let occurrences = matches
        .get_occurrences::<OsString>(name)
        .expect("option occurrences");
    for (index, occurrence) in indices.step_by(2).zip(occurrences) {
        let [number, value]: [&OsString; 2] = occurrence
            .collect::<Vec<_>>()
            .try_into()
            .expect("one library number and value per occurrence");
        let number = number
            .to_str()
            .and_then(|id| id.parse().ok())
            .ok_or_else(|| {
                error(format!(
                    "--{name} requires a library number before the file or orientation"
                ))
            })?;
        events.push(InputEvent {
            index,
            kind,
            number,
            field,
            value: value.clone(),
        });
    }
    Ok(())
}

fn read_orientation(value: &OsStr) -> ParseResult<LibraryOrientation> {
    match value.to_str() {
        Some("fr") => Ok(LibraryOrientation::Fr),
        Some("rf") => Ok(LibraryOrientation::Rf),
        Some("ff") => Ok(LibraryOrientation::Ff),
        _ => Err(error("library orientation must be fr, rf, or ff")),
    }
}

fn input_file(value: &OsStr) -> ParseResult<InputFile> {
    let explicit = value
        .to_str()
        .and_then(|text| text.split_once(':'))
        .and_then(|(prefix, path)| ReadFormat::from_extension(prefix).map(|format| (format, path)));
    if let Some((format, path)) = explicit {
        Ok(InputFile {
            path: absolute_path(Path::new(path))?,
            format: Some(format),
        })
    } else {
        Ok(InputFile {
            path: absolute_path(Path::new(value))?,
            format: None,
        })
    }
}

fn input_libraries(events: Vec<InputEvent>, test_mode: bool) -> ParseResult<Vec<InputLibrary>> {
    let mut libraries = Vec::<InputLibrary>::new();
    for event in events {
        let index = if let Some(index) = libraries
            .iter()
            .position(|lib| lib.kind == event.kind && lib.number == event.number)
        {
            index
        } else {
            let index = libraries.len();
            libraries.push(InputLibrary::new(event.kind, event.number));
            index
        };
        let library = &mut libraries[index];
        match event.field {
            InputField::Left => library.left.push(input_file(&event.value)?),
            InputField::Right => library.right.push(input_file(&event.value)?),
            InputField::Interlaced => library.interlaced.push(input_file(&event.value)?),
            InputField::Merged => library.merged.push(input_file(&event.value)?),
            InputField::Single => library.single.push(input_file(&event.value)?),
            InputField::Orientation => library.orientation = read_orientation(&event.value)?,
        }
    }

    libraries.retain(|library| {
        library.files().next().is_some()
            || (test_mode && library.kind == LibraryType::PairedEnd && library.number == 1)
    });
    for library in &mut libraries {
        let paired = !library.left.is_empty()
            || !library.right.is_empty()
            || !library.interlaced.is_empty()
            || !library.merged.is_empty();
        let bundled_pair =
            test_mode && library.kind == LibraryType::PairedEnd && library.number == 1;
        if !paired && !bundled_pair && library.kind == LibraryType::PairedEnd {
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
    Ok(libraries)
}

fn validate_inline(
    libraries: &[InputLibrary],
    mode: WorkflowMode,
    stages: PipelineSelection,
    ion_torrent: bool,
) -> ParseResult<()> {
    if libraries.is_empty() {
        return Err(error("at least one file with reads is required"));
    }
    let mut seen = HashSet::new();
    for library in libraries {
        if library.left.len() != library.right.len() {
            return Err(error(format!(
                "library {} has {} forward and {} reverse read files",
                library.number,
                library.left.len(),
                library.right.len(),
            )));
        }
        for file in library.files() {
            check_file(&file.path)?;
            check_read_format(file, library.kind, stages, ion_torrent)?;
            if !seen.insert(file.path.as_path()) {
                return Err(error(format!(
                    "read file was specified more than once: {}",
                    file.path.display()
                )));
            }
        }
    }
    if !libraries
        .iter()
        .any(|library| READS_TYPES_USED_IN_CONSTRUCTION.contains(&library.kind))
    {
        return Err(error(
            "the input requires a primary paired-end, single, or high-quality mate-pair library",
        ));
    }
    if mode.is_rna()
        && libraries
            .iter()
            .any(|library| !READS_TYPES_USED_IN_RNA_SEQ.contains(&library.kind))
    {
        return Err(error(
            "an input library type is incompatible with RNA-Seq mode",
        ));
    }
    if mode.is_meta() && !mode.is_rna_viral() && stages.assemble() {
        let paired = libraries
            .iter()
            .filter(|lib| lib.kind == LibraryType::PairedEnd)
            .count();
        let graph = libraries
            .iter()
            .filter(|lib| lib.kind == LibraryType::AssemblyGraph)
            .count();
        let long = libraries
            .iter()
            .filter(|lib| {
                matches!(
                    lib.kind,
                    LibraryType::PacBioReads | LibraryType::NanoporeReads
                )
            })
            .count();
        if libraries.len() > paired.max(1) + graph.max(1) + long.max(1) {
            return Err(error(
                "input library composition is incompatible with metagenomic assembly",
            ));
        }
    }
    Ok(())
}

fn check_read_format(
    file: &InputFile,
    kind: LibraryType,
    stages: PipelineSelection,
    ion_torrent: bool,
) -> ParseResult<()> {
    use LibraryType::*;
    use ReadFormat::*;
    let incorrect_format =
        |message| error_with_status(message, ErrorCodes::InvalidInputFormat as u8);
    let format = file.effective_format().ok_or_else(|| {
        incorrect_format(format!("unsupported read format: {}", file.path.display()))
    })?;
    if format == Bam && !ion_torrent {
        return Err(incorrect_format(format!(
            "BAM input requires --iontorrent: {}",
            file.path.display()
        )));
    }
    let long = matches!(
        kind,
        PacBioReads | SangerReads | NanoporeReads | TrustedContigs | UntrustedContigs | FlRnaReads
    );
    if stages.correct_reads() && !long && !matches!(format, Fastq | FastqGzip | Bam) {
        return Err(incorrect_format(format!(
            "error correction requires FASTQ or Ion Torrent BAM input: {}",
            file.path.display()
        )));
    }
    if matches!(kind, TrustedContigs | UntrustedContigs) && !matches!(format, Fasta | FastaGzip) {
        return Err(incorrect_format(format!(
            "contigs must be in FASTA format: {}",
            file.path.display()
        )));
    }
    if kind == AssemblyGraph && format != Gfa {
        return Err(incorrect_format(format!(
            "assembly graph must be in GFA format: {}",
            file.path.display()
        )));
    }
    Ok(())
}
