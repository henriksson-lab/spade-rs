//! Local short-read assembly with replayable packed inputs and direct sequence output.

mod reads;

pub use crate::common::alignment::bwa_index::GraphAligner;
pub use crate::common::library::library_fwd::LibraryOrientation as Orientation;
pub use reads::{Library, ReadBatch, ReadDataset, ReadSource};

use std::io;
use std::ops::Range;
use std::path::{PathBuf, absolute};
use std::sync::Arc;

use crate::common::{
    configs::launch_info::Dataset,
    io::reads::{
        binary_streams::portion_read_range,
        io_helper::{BinarySingleStream, BinarySingleStreams},
        rc_reader_wrapper::rc_wrap,
        read_stream::ReadStreamSource,
        single_read::SingleReadSeq,
    },
    utils::{filesystem::file_limit::PreserveFileLimit, memory_limit::StageMemoryLimit},
};
use crate::include::k_range::{MAX_K, MIN_K};
use crate::projects::spades::{
    contig_output_stage::{ContigOutputConfig, Kind, visit_sequence_products},
    main::IterationConfig,
    pipeline::{
        build_library_assembly_stages,
        spades_pipeline::{
            options_storage::{
                BASE_STAGE, ExecutionOptions, InputData, KmerIterations, PipelineSelection,
                ResumeMode, WorkflowMode, WorkflowOptions,
            },
            stages::{
                spades_iteration_stage::IterationStage, spades_stage::generate_k_with_read_length,
            },
        },
    },
};

/// Sequence products materialized at the end of assembly.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AssemblyProducts {
    #[default]
    Both,
    Contigs,
    Scaffolds,
}

/// Options for an isolate or metaSPAdes assembly-only run.
#[derive(Clone, Debug)]
pub struct AssemblyOptions {
    mode: WorkflowMode,
    k_mers: KmerIterations,
    threads: Option<usize>,
    memory_gib: Option<usize>,
    graph_aligner: GraphAligner,
    scratch_parent: Option<PathBuf>,
    products: AssemblyProducts,
}

impl AssemblyOptions {
    pub fn isolate() -> Self {
        Self::for_mode(WorkflowMode::Isolate)
    }

    pub fn meta() -> Self {
        Self::for_mode(WorkflowMode::Meta)
    }

    fn for_mode(mode: WorkflowMode) -> Self {
        Self {
            mode,
            k_mers: KmerIterations::Default,
            threads: None,
            memory_gib: None,
            graph_aligner: GraphAligner::default(),
            scratch_parent: None,
            products: AssemblyProducts::Both,
        }
    }

    /// Use explicit odd k-mer sizes. The workflow runs usable sizes in ascending order.
    pub fn with_k_mers(mut self, sizes: impl IntoIterator<Item = u8>) -> Self {
        self.k_mers = KmerIterations::Explicit(sizes.into_iter().collect());
        self
    }

    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads);
        self
    }

    pub fn with_memory_gib(mut self, memory_gib: usize) -> Self {
        self.memory_gib = Some(memory_gib);
        self
    }

    pub fn with_graph_aligner(mut self, graph_aligner: GraphAligner) -> Self {
        self.graph_aligner = graph_aligner;
        self
    }

    /// Place the automatically removed scratch directory inside an existing directory.
    pub fn with_scratch_parent(mut self, parent: impl Into<PathBuf>) -> Self {
        self.scratch_parent = Some(parent.into());
        self
    }

    pub fn with_products(mut self, products: AssemblyProducts) -> Self {
        self.products = products;
        self
    }

    fn validate(&self, reads: &ReadDataset<'_>) -> io::Result<()> {
        self.graph_aligner.ensure_available()?;
        reads.validate(self.mode == WorkflowMode::Meta)?;
        if self.threads == Some(0) || self.memory_gib == Some(0) {
            return Err(invalid_input(
                "thread count and memory budget must be positive",
            ));
        }
        if let KmerIterations::Explicit(sizes) = &self.k_mers {
            let mut used = [false; 256];
            if sizes.is_empty()
                || sizes.iter().any(|&k| {
                    let k = usize::from(k);
                    !(MIN_K..MAX_K).contains(&k)
                        || k > 127
                        || k % 2 == 0
                        || std::mem::replace(&mut used[k], true)
                })
            {
                return Err(invalid_input(
                    "k-mer sizes must be distinct odd sizes in the supported range",
                ));
            }
        }
        Ok(())
    }

    fn workflow(&self, output_dir: PathBuf) -> WorkflowOptions {
        WorkflowOptions {
            mode: self.mode,
            input: InputData::Inline(Vec::new()),
            stages: PipelineSelection::AssemblyOnly,
            resume: ResumeMode::Fresh,
            stop_after: None,
            k_mers: self.k_mers.clone(),
            correction: Default::default(),
            assembly: crate::projects::spades::pipeline::spades_pipeline::options_storage::AssemblyOptions {
                graph_aligner: Some(self.graph_aligner),
                ..Default::default()
            },
            execution: ExecutionOptions {
                threads: self.threads,
                memory_gib: self.memory_gib,
                ..ExecutionOptions::default()
            },
            output_dir,
            tmp_dir: None,
            test_mode: false,
        }
    }
}

#[derive(Debug)]
pub enum AssemblyError {
    Options(io::Error),
    Scratch(io::Error),
    Input { library: usize, source: io::Error },
    Stage { k: u8, source: io::Error },
    Output(io::Error),
}

impl std::fmt::Display for AssemblyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Options(error) => write!(f, "invalid assembly options: {error}"),
            Self::Scratch(error) => write!(f, "assembly scratch: {error}"),
            Self::Input { library, source } => write!(f, "input library {library}: {source}"),
            Self::Stage { k, source } => write!(f, "assembly iteration K{k}: {source}"),
            Self::Output(error) => write!(f, "assembly output: {error}"),
        }
    }
}

impl std::error::Error for AssemblyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(match self {
            Self::Options(error) | Self::Scratch(error) | Self::Output(error) => error,
            Self::Input { source, .. } | Self::Stage { source, .. } => source,
        })
    }
}

/// Where an assembled sequence would appear in the CLI output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AssemblyProduct {
    Contig,
    Scaffold,
}

#[derive(Clone, Debug)]
pub struct AssemblyRecord {
    name: String,
    sequence: Vec<u8>,
    coverage: f64,
}

impl AssemblyRecord {
    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn sequence(&self) -> &[u8] {
        &self.sequence
    }

    pub fn coverage(&self) -> f64 {
        self.coverage
    }
}

#[derive(Clone, Copy, Debug)]
pub struct AssemblyRecordRef<'a> {
    pub product: AssemblyProduct,
    pub name: &'a str,
    pub sequence: &'a [u8],
    pub coverage: f64,
}

#[derive(Clone, Debug, Default)]
pub struct AssemblySummary {
    pub k_mers: Vec<u8>,
    pub contigs: usize,
    pub scaffolds: usize,
}

#[derive(Debug, Default)]
pub struct Assembly {
    contigs: Vec<AssemblyRecord>,
    scaffolds: Vec<AssemblyRecord>,
    summary: AssemblySummary,
}

impl Assembly {
    pub fn contigs(&self) -> &[AssemblyRecord] {
        &self.contigs
    }

    pub fn scaffolds(&self) -> &[AssemblyRecord] {
        &self.scaffolds
    }

    pub fn summary(&self) -> &AssemblySummary {
        &self.summary
    }
}

/// Assemble short reads and own the requested products.
pub fn assemble(
    options: &AssemblyOptions,
    reads: ReadDataset<'_>,
) -> Result<Assembly, AssemblyError> {
    let mut assembly = Assembly::default();
    assembly.summary = assemble_records(options, reads, |kind, record| {
        match kind {
            AssemblyProduct::Contig => assembly.contigs.push(record),
            AssemblyProduct::Scaffold => assembly.scaffolds.push(record),
        }
        Ok(())
    })?;
    Ok(assembly)
}

/// Deliver requested sequences serially in CLI order on the caller's thread.
pub fn assemble_into(
    options: &AssemblyOptions,
    reads: ReadDataset<'_>,
    mut sink: impl FnMut(AssemblyRecordRef<'_>) -> io::Result<()>,
) -> Result<AssemblySummary, AssemblyError> {
    assemble_records(options, reads, |product, record| {
        sink(AssemblyRecordRef {
            product,
            name: &record.name,
            sequence: &record.sequence,
            coverage: record.coverage,
        })
    })
}

fn assemble_records(
    options: &AssemblyOptions,
    reads: ReadDataset<'_>,
    mut output: impl FnMut(AssemblyProduct, AssemblyRecord) -> io::Result<()>,
) -> Result<AssemblySummary, AssemblyError> {
    options.validate(&reads).map_err(AssemblyError::Options)?;
    let mut scratch_builder = tempfile::Builder::new();
    scratch_builder.prefix("spades-assembly-");
    let scratch = match &options.scratch_parent {
        Some(parent) => scratch_builder.tempdir_in(parent),
        None => scratch_builder.tempdir(),
    }
    .map_err(AssemblyError::Scratch)?;
    let root = absolute(scratch.path()).map_err(AssemblyError::Scratch)?;
    let workflow = options.workflow(root.clone());
    let _files = PreserveFileLimit::new();
    let _budget = StageMemoryLimit::set(workflow.execution.memory_gib(), true)
        .map_err(AssemblyError::Options)?;
    let threads = workflow
        .execution
        .threads()
        .min(std::thread::available_parallelism().map_or(1, usize::from));
    let binary_path = root.join(".bin_reads");
    std::fs::create_dir(&binary_path).map_err(AssemblyError::Scratch)?;
    let (reads, read_length) = reads.prepare(threads, &binary_path)?;
    let k_mers =
        generate_k_with_read_length(&workflow, read_length).map_err(AssemblyError::Options)?;
    let mut summary = AssemblySummary {
        k_mers,
        ..AssemblySummary::default()
    };
    let mut previous_contigs = None;
    for (index, &k) in summary.k_mers.iter().enumerate() {
        let stage_error = |source| AssemblyError::Stage { k, source };
        let iteration = IterationStage {
            k,
            previous_k: index.checked_sub(1).map(|i| summary.k_mers[i]),
            last_one: index + 1 == summary.k_mers.len(),
        };
        let paths = iteration
            .generate_config(
                &workflow,
                &root.join("dataset.info"),
                &workflow.tmp_dir(),
                BASE_STAGE,
                &[],
                None,
            )
            .map_err(stage_error)?;
        let config = IterationConfig::load_with_dataset(
            &paths,
            Dataset {
                reads: reads.clone(),
                ..Dataset::default()
            },
        )
        .map_err(stage_error)?;
        let (mut context, base, overlays) = config.create_context().map_err(stage_error)?;
        context.additional_contigs = previous_contigs
            .take()
            .map(|contigs| contig_streams(contigs, context.launch.max_threads));
        let mut stages =
            build_library_assembly_stages(&context, &base, &overlays).map_err(stage_error)?;
        let entry = context.launch.entry_point.clone();
        stages
            .run(&mut context, Some(&entry))
            .map_err(stage_error)?;

        if iteration.last_one {
            let config = ContigOutputConfig::load(&base, &overlays).map_err(stage_error)?;
            visit_sequence_products(
                &context.launch,
                &context.pack,
                &config,
                options.products != AssemblyProducts::Scaffolds,
                options.products != AssemblyProducts::Contigs,
                |kind, name, sequence, coverage| {
                    let product = if kind == Kind::FinalContigs {
                        summary.contigs += 1;
                        AssemblyProduct::Contig
                    } else {
                        summary.scaffolds += 1;
                        AssemblyProduct::Scaffold
                    };
                    output(
                        product,
                        AssemblyRecord {
                            name,
                            sequence,
                            coverage,
                        },
                    )
                },
            )
            .map_err(AssemblyError::Output)?;
        } else {
            let graph = &context.pack.graph;
            previous_contigs = Some(
                graph
                    .canonical_edges()
                    .map(|edge| {
                        SingleReadSeq::new(graph.edge_data(edge).nucls().clone(), (0, 0), u64::MAX)
                    })
                    .collect::<Arc<[SingleReadSeq]>>(),
            );
        }
    }
    Ok(summary)
}

fn contig_streams(contigs: Arc<[SingleReadSeq]>, threads: usize) -> BinarySingleStreams {
    let mut streams = BinarySingleStreams::default();
    for thread in 0..threads {
        let portion = portion_read_range(contigs.len(), threads, thread);
        let cursor = ContigCursor {
            contigs: Arc::clone(&contigs),
            index: portion.start,
            portion,
        };
        streams.push_back(rc_wrap(BinarySingleStream::new(cursor)));
    }
    streams
}

struct ContigCursor {
    contigs: Arc<[SingleReadSeq]>,
    portion: Range<usize>,
    index: usize,
}

impl ReadStreamSource<SingleReadSeq> for ContigCursor {
    fn is_open(&self) -> bool {
        true
    }

    fn eof(&mut self) -> bool {
        self.index >= self.portion.end
    }

    fn read(&mut self, value: &mut SingleReadSeq) -> io::Result<()> {
        if self.eof() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        value.clone_from(&self.contigs[self.index]);
        self.index += 1;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.index = self.portion.end;
        Ok(())
    }

    fn reset(&mut self) -> io::Result<()> {
        self.index = self.portion.start;
        Ok(())
    }
}

fn invalid_input(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}
