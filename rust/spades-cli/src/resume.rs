// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::HashSet,
    ffi::{OsStr, OsString},
    fs,
    path::Path,
};

use spades_core::{
    common::{
        configs::{config_common::InfoTree, launch_info::LaunchInfo},
        library::library_fwd::{LibraryOrientation, LibraryType},
        pipeline::stage::Checkpoints,
    },
    projects::spades::pipeline::spades_pipeline::options_storage::{
        GridEngine, InputData, InputFile, InputLibrary, KmerIterations, PhredOffset,
        PipelineSelection, ReadFormat, ResumeMode, StrandSpecificity, WorkflowMode,
        WorkflowOptions,
    },
};

use crate::options_parser::{
    ParseResult, VERSION, error, parse_from_with_status, parse_saved_args, validate_mode,
    validate_polishing_aligner, validate_stage,
};

pub struct ResolvedInvocation {
    pub options: WorkflowOptions,
    /// Starting command, with the current restart options and absolute data paths.
    /// The caller can join this with tabs for the first line of params.txt.
    pub normalized_argv: Vec<String>,
    /// The prior requested schedule when this restart supplies a new -k value.
    pub original_k_mers: Option<KmerIterations>,
}

pub fn resolve_from(
    args: impl IntoIterator<Item = impl Into<OsString>>,
) -> Result<ResolvedInvocation, clap::Error> {
    resolve_from_with_status(args).map_err(Into::into)
}

pub fn resolve_from_with_status(
    args: impl IntoIterator<Item = impl Into<OsString>>,
) -> ParseResult<ResolvedInvocation> {
    let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
    let mut request = parse_from_with_status(args.iter().cloned())?;
    let program = args
        .first()
        .and_then(|program| program.to_str())
        .unwrap_or("spades");
    if request.resume == ResumeMode::Fresh {
        pin_graph_aligner(&mut request)?;
        let normalized_argv = normalized_argv(program, &request)?;
        return Ok(ResolvedInvocation {
            options: request,
            normalized_argv,
            original_k_mers: None,
        });
    }

    let prior_command = read_prior_command(&request.output_dir.join("params.txt"))?;
    let prior_program = prior_command
        .first()
        .and_then(|program| program.to_str())
        .unwrap_or("spades");
    verify_launcher(program, prior_program)?;
    let mut resolved = parse_saved_args(&prior_command, &request.output_dir)?;
    let original_k_mers = if let ResumeMode::Restart(stage) = &request.resume {
        let old_schedule =
            (request.k_mers != KmerIterations::Default).then(|| resolved.k_mers.clone());
        apply_restart_overrides(&mut resolved, &request);
        validate_stage(Some(stage), resolved.stages, &resolved.correction)?;
        old_schedule
    } else {
        None
    };
    resolved.stop_after = request.stop_after;
    validate_mode(
        resolved.mode,
        resolved.stages,
        &resolved.correction,
        &resolved.assembly,
    )?;
    validate_polishing_aligner(resolved.stages, &resolved.correction)?;
    validate_stage(
        resolved.stop_after.as_ref(),
        resolved.stages,
        &resolved.correction,
    )?;

    let normalized_argv = normalized_argv(prior_program, &resolved)?;
    let processed = request.output_dir.join("input_dataset.yaml");
    if processed.is_file() {
        resolved.input = InputData::Yaml(processed);
    }
    resolved.resume = request.resume;
    Ok(ResolvedInvocation {
        options: resolved,
        normalized_argv,
        original_k_mers,
    })
}

fn pin_graph_aligner(options: &mut WorkflowOptions) -> ParseResult<()> {
    if !options.stages.assemble() || options.assembly.graph_aligner.is_some() {
        return Ok(());
    }

    let configured = if let Some(directory) = &options.execution.configs_dir {
        let filename = directory.join("debruijn/config.info");
        InfoTree::from_path(&filename)
            .and_then(|base| LaunchInfo::configured_graph_aligner(&base))
            .map_err(|failure| error(format!("{}: {failure}", filename.display())))?
    } else {
        None
    };
    options.assembly.graph_aligner = Some(configured.unwrap_or_default());
    Ok(())
}

fn read_prior_command(params: &Path) -> ParseResult<Vec<OsString>> {
    let contents = fs::read_to_string(params)
        .map_err(|failure| error(format!("could not read {}: {failure}", params.display())))?;
    let mut lines = contents.lines();
    let command = lines
        .next()
        .and_then(|line| line.strip_prefix("Command line: "))
        .ok_or_else(|| {
            error(format!(
                "{} is missing the previous SPAdes command line",
                params.display()
            ))
        })?;
    let version = lines
        .find_map(|line| line.split_once("SPAdes version:"))
        .map(|(_, version)| version.trim())
        .ok_or_else(|| {
            error(format!(
                "{} is missing the previous SPAdes version",
                params.display()
            ))
        })?;
    if version != VERSION.trim() {
        return Err(error(format!(
            "SPAdes version of the previous run ({version}) differs from the current version ({})",
            VERSION.trim(),
        )));
    }

    let command = command.strip_suffix('\t').unwrap_or(command);
    let argv: Vec<OsString> = command.split('\t').map(OsString::from).collect();
    if argv.len() < 2 || argv[0].is_empty() {
        return Err(error(format!(
            "{} is missing the previous SPAdes arguments",
            params.display()
        )));
    }
    Ok(argv)
}

fn verify_launcher(current: &str, previous: &str) -> ParseResult<()> {
    fn basename(program: &str) -> &OsStr {
        let path = Path::new(program);
        match path.extension().and_then(OsStr::to_str) {
            Some("py" | "exe") => path.file_stem(),
            _ => path.file_name(),
        }
        .unwrap_or_else(|| OsStr::new(program))
    }

    let previous_name = basename(previous);
    let current_name = basename(current);
    if previous_name != current_name && current_name != "spades" {
        return Err(error(format!(
            "the previous run used {}, but this command used {}",
            previous_name.to_string_lossy(),
            current_name.to_string_lossy(),
        )));
    }
    Ok(())
}

macro_rules! update_options {
    ($destination:expr, $source:expr, $($field:ident),+ $(,)?) => {
        $(if let Some(value) = ($source).$field.clone() {
            ($destination).$field = Some(value);
        })+
    };
}

fn apply_restart_overrides(resolved: &mut WorkflowOptions, request: &WorkflowOptions) {
    if request.k_mers != KmerIterations::Default {
        resolved.k_mers = request.k_mers.clone();
    }
    update_options!(resolved, request, tmp_dir);
    update_options!(
        resolved.correction,
        request.correction,
        phred_offset,
        disable_gzip_output,
        careful,
        mismatch_correction,
        polishing_aligner,
    );
    update_options!(
        resolved.assembly,
        request.assembly,
        graph_aligner,
        disable_rr,
        coverage_cutoff,
        hidden_coverage_cutoff,
        read_coverage_threshold,
        gfa11,
        frugal,
        save_graph_pack,
        custom_hmms,
        reference,
        series_analysis,
    );
    update_options!(
        resolved.execution,
        request.execution,
        threads,
        memory_gib,
        checkpoints,
        developer_mode,
        stage_diagnostics,
        time_tracer,
        read_buffer_size,
        only_generate_config,
        no_clear_after,
        configs_dir,
    );
    update_options!(
        resolved.execution.grid,
        request.execution.grid,
        engine,
        queue,
        nodes,
        time,
        extra,
        wait,
        profile,
        coredump,
    );
}

fn normalized_argv(program: &str, options: &WorkflowOptions) -> ParseResult<Vec<String>> {
    let mut argv = vec![program.to_owned()];
    let modes: &[&str] = match options.mode {
        WorkflowMode::Standard => &[],
        WorkflowMode::Isolate => &["--isolate"],
        WorkflowMode::SingleCell => &["--sc"],
        WorkflowMode::LargeGenome => &["--large-genome"],
        WorkflowMode::Meta => &["--meta"],
        WorkflowMode::Rna => &["--rna"],
        WorkflowMode::Plasmid => &["--plasmid"],
        WorkflowMode::MetaPlasmid => &["--metaplasmid"],
        WorkflowMode::MetaViral => &["--metaviral"],
        WorkflowMode::RnaViral => &["--rnaviral"],
        WorkflowMode::Biosynthetic => &["--bio"],
        WorkflowMode::Corona => &["--corona"],
        WorkflowMode::Sewage => &["--sewage"],
        WorkflowMode::CoronaSewage => &["--corona", "--sewage"],
    };
    argv.extend(modes.iter().map(|&flag| flag.to_owned()));
    if options.test_mode {
        argv.push("--test".into());
    } else {
        argv.extend(["-o".to_owned(), path_string(&options.output_dir)?]);
    }
    match &options.input {
        InputData::Yaml(path) => push_value(&mut argv, "dataset", path_string(path)?),
        InputData::Inline(libraries)
        | InputData::BundledTest {
            additional: libraries,
        } => {
            push_libraries(&mut argv, libraries)?;
        }
        InputData::Resume => {
            return Err(error(
                "cannot persist a resume command without its starting inputs",
            ));
        }
    }
    match options.stages {
        PipelineSelection::All => {}
        PipelineSelection::CorrectionOnly => argv.push("--only-error-correction".into()),
        PipelineSelection::AssemblyOnly => argv.push("--only-assembler".into()),
    }
    match &options.k_mers {
        KmerIterations::Default => {}
        KmerIterations::Auto => argv.extend(["-k".into(), "auto".into()]),
        KmerIterations::Explicit(sizes) => {
            let sizes = sizes
                .iter()
                .map(u8::to_string)
                .collect::<Vec<_>>()
                .join(",");
            argv.extend(["-k".into(), sizes]);
        }
    }

    let correction = &options.correction;
    push_flag(&mut argv, "iontorrent", Some(correction.ion_torrent));
    if let Some(offset) = correction.phred_offset {
        match offset {
            PhredOffset::Auto => push_value(&mut argv, "phred-offset", "auto"),
            PhredOffset::Explicit(offset) => push_value(&mut argv, "phred-offset", offset),
        }
    }
    push_toggle(
        &mut argv,
        "disable-gzip-output",
        correction.disable_gzip_output,
    );
    push_toggle(&mut argv, "careful", correction.careful);
    if options.stages.assemble()
        && correction
            .mismatch_correction
            .or(correction.careful)
            .unwrap_or_default()
    {
        push_value(
            &mut argv,
            "polishing-aligner",
            correction.polishing_aligner.unwrap_or_default().as_str(),
        );
    }
    push_toggle(
        &mut argv,
        "mismatch-correction",
        correction.mismatch_correction,
    );

    let assembly = &options.assembly;
    push_toggle(&mut argv, "disable-rr", assembly.disable_rr);
    push_toggle(&mut argv, "gfa11", assembly.gfa11);
    push_toggle(&mut argv, "frugal", assembly.frugal);
    push_flag(&mut argv, "save-gp", assembly.save_graph_pack);
    push_optional(&mut argv, "cov-cutoff", assembly.coverage_cutoff);
    push_optional(
        &mut argv,
        "hidden-cov-cutoff",
        assembly.hidden_coverage_cutoff,
    );
    push_optional(
        &mut argv,
        "read-cov-threshold",
        assembly.read_coverage_threshold,
    );
    if let Some(strand) = assembly.strand_specificity {
        match strand {
            StrandSpecificity::Unstranded => {}
            StrandSpecificity::Fr => push_value(&mut argv, "ss", "fr"),
            StrandSpecificity::Rf => push_value(&mut argv, "ss", "rf"),
        }
    }
    push_path(&mut argv, "custom-hmms", assembly.custom_hmms.as_deref())?;
    push_path(&mut argv, "reference", assembly.reference.as_deref())?;
    push_path(
        &mut argv,
        "series-analysis",
        assembly.series_analysis.as_deref(),
    )?;
    push_optional(
        &mut argv,
        "graph-aligner",
        assembly.graph_aligner.map(|aligner| aligner.as_str()),
    );

    let execution = &options.execution;
    push_optional(&mut argv, "threads", execution.threads);
    push_optional(&mut argv, "memory", execution.memory_gib);
    if let Some(checkpoints) = &execution.checkpoints {
        let value = match checkpoints {
            Checkpoints::None => "none",
            Checkpoints::All => "all",
            Checkpoints::Last => "last",
            Checkpoints::Stage(stage) => stage.as_str(),
        };
        push_value(&mut argv, "checkpoints", value);
    }
    push_toggle(&mut argv, "debug", execution.developer_mode);
    push_toggle(&mut argv, "stage-diagnostics", execution.stage_diagnostics);
    push_flag(&mut argv, "trace-time", execution.time_tracer);
    push_flag(
        &mut argv,
        "only-generate-config",
        execution.only_generate_config,
    );
    push_flag(&mut argv, "no-clear-after", execution.no_clear_after);
    push_optional(&mut argv, "read-buffer-size", execution.read_buffer_size);
    push_path(&mut argv, "configs-dir", execution.configs_dir.as_deref())?;
    push_path(&mut argv, "tmp-dir", options.tmp_dir.as_deref())?;
    push_optional(&mut argv, "stop-after", options.stop_after.as_ref());

    let grid = &execution.grid;
    if let Some(engine) = grid.engine {
        let engine = match engine {
            GridEngine::Local => "local",
            GridEngine::Mpi => "mpi",
            GridEngine::Slurm => "slurm",
            GridEngine::SaveYaml => "save_yaml",
            GridEngine::SaveMpiSh => "save_mpi_sh",
        };
        push_value(&mut argv, "grid-engine", engine);
    }
    push_optional(&mut argv, "grid-queue", grid.queue.as_ref());
    push_optional(&mut argv, "grid-extra", grid.extra.as_ref());
    push_optional(&mut argv, "grid-time", grid.time.as_ref());
    push_optional(&mut argv, "grid-nnodes", grid.nodes);
    push_flag(&mut argv, "grid-wait", grid.wait);
    push_flag(&mut argv, "grid-profile", grid.profile);
    push_flag(&mut argv, "grid-coredump", grid.coredump);
    if argv.iter().any(|arg| arg.contains(['\n', '\r', '\t'])) {
        return Err(error(
            "command line arguments containing tabs or newlines cannot be saved in params.txt",
        ));
    }
    Ok(argv)
}

fn path_string(path: &Path) -> ParseResult<String> {
    path.to_str()
        .map(str::to_owned)
        .ok_or_else(|| error(format!("path is not UTF-8: {}", path.display())))
}

fn file_argument(file: &InputFile) -> ParseResult<String> {
    let path = path_string(&file.path)?;
    let prefix = match file.format {
        None => return Ok(path),
        Some(ReadFormat::Fastq) => "fastq",
        Some(ReadFormat::FastqGzip) => "fastq.gz",
        Some(ReadFormat::Fasta) => "fasta",
        Some(ReadFormat::FastaGzip) => "fasta.gz",
        Some(ReadFormat::Bam) => "bam",
        Some(ReadFormat::Sra) => "sra",
        Some(ReadFormat::Gfa) => "gfa",
    };
    Ok(format!("{prefix}:{path}"))
}

fn push_libraries(argv: &mut Vec<String>, libraries: &[InputLibrary]) -> ParseResult<()> {
    let mut singles = HashSet::new();
    for lib in libraries {
        let number = lib.number.to_string();
        let kind = match lib.kind {
            LibraryType::PairedEnd => "pe",
            LibraryType::MatePairs => "mp",
            LibraryType::HqMatePairs => "hqmp",
            _ => {
                let name = match lib.kind {
                    LibraryType::SingleReads if singles.insert(lib.number) => "s",
                    LibraryType::SingleReads => "pe-s",
                    LibraryType::SangerReads => "sanger",
                    LibraryType::PacBioReads => "pacbio",
                    LibraryType::NanoporeReads => "nanopore",
                    LibraryType::TrustedContigs => "trusted-contigs",
                    LibraryType::UntrustedContigs => "untrusted-contigs",
                    LibraryType::FlRnaReads => "fl-rna",
                    LibraryType::AssemblyGraph => "assembly-graph",
                    kind => {
                        return Err(error(format!("cannot encode inline library type {kind:?}")));
                    }
                };
                for file in &lib.single {
                    if lib.kind == LibraryType::SingleReads {
                        argv.extend([format!("--{name}"), number.clone(), file_argument(file)?]);
                    } else {
                        push_value(argv, name, file_argument(file)?);
                    }
                }
                continue;
            }
        };

        // Create the group even if the bundled test data will supply its reads.
        let orientation = match lib.orientation {
            LibraryOrientation::Fr => Some("fr"),
            LibraryOrientation::Rf => Some("rf"),
            LibraryOrientation::Ff => Some("ff"),
            _ => None,
        };
        if let Some(orientation) = orientation {
            argv.extend([format!("--{kind}-or"), number.clone(), orientation.into()]);
        }
        for (suffix, files) in [
            ("1", &lib.left),
            ("2", &lib.right),
            ("12", &lib.interlaced),
            ("m", &lib.merged),
            ("s", &lib.single),
        ] {
            for file in files {
                argv.extend([
                    format!("--{kind}-{suffix}"),
                    number.clone(),
                    file_argument(file)?,
                ]);
            }
        }
    }
    Ok(())
}

fn push_path(argv: &mut Vec<String>, name: &str, path: Option<&Path>) -> ParseResult<()> {
    if let Some(path) = path {
        push_value(argv, name, path_string(path)?);
    }
    Ok(())
}

fn push_value(argv: &mut Vec<String>, name: &str, value: impl std::fmt::Display) {
    argv.push(format!("--{name}={value}"));
}

fn push_optional(argv: &mut Vec<String>, name: &str, value: Option<impl std::fmt::Display>) {
    if let Some(value) = value {
        push_value(argv, name, value);
    }
}

fn push_flag(argv: &mut Vec<String>, name: &str, value: Option<bool>) {
    if value == Some(true) {
        argv.push(format!("--{name}"));
    }
}

fn push_toggle(argv: &mut Vec<String>, name: &str, value: Option<bool>) {
    match value {
        Some(true) => argv.push(format!("--{name}")),
        Some(false) => argv.push(format!("--{name}:false")),
        None => {}
    }
}
