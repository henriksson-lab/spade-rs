// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, VecDeque};
use std::fs;
use std::io;
use std::sync::{Mutex, RwLock};
use std::thread;

use super::hybrid_gap_closer::{GapStorage, HybridGapCloser, spoa_consensus, trivial_consensus};
use crate::common::alignment::bwa_index::{AlignmentMode, GraphAligner};
use crate::common::alignment::gap_info::{
    GapDescription, GapRead, create_gap_info_try_fix_overlap,
};
use crate::common::alignment::long_read_mapper::{LongReadMapper, TrustedAlignerConfig};
use crate::common::alignment::long_read_storage::PathStorage;
use crate::common::alignment::pacbio::g_aligner::GAligner;
use crate::common::alignment::pacbio::pacbio_read_structures::StatsCounter;
use crate::common::alignment::sequence_mapper::BasicSequenceMapper;
use crate::common::alignment::sequence_mapper_notifier::{
    SequenceMapperListener, SequenceMapperNotifier,
};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::graph_support::basic_vertex_conditions::{
    TerminalVertexCondition, VertexCondition,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::assembly_graph::stats::picture_dump::InfoPrinterPos;
use crate::common::configs::aligner_config::PacbioProcessor;
use crate::common::configs::config_common::InfoTree;
use crate::common::io::dataset_support::dataset_readers::single_easy_readers;
use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::file_reader::FileReadStream;
use crate::common::io::reads::io_helper::{SingleStream, SingleStreams};
use crate::common::io::reads::multifile_reader::multifile_wrap;
use crate::common::io::reads::single_read::{SingleRead, SingleReadSeq};
use crate::common::io::reads::wrapper_collection::FixingWrapper;
use crate::common::library::library::SequencingLibraryBase;
use crate::common::library::library_fwd::LibraryType;
use crate::common::pipeline::assembly_context::AssemblyContext;
use crate::common::pipeline::graph_pack::GraphPack;
use crate::common::pipeline::graph_pack_helpers::{detach_edge_index, ensure_basic_mapping};
use crate::common::pipeline::stage::{AssemblyStage, SavesPolicy};

pub struct GapTrackingListener<'g, 's> {
    graph: &'g PositionGraph,
    gap_storage: Mutex<&'s mut GapStorage>,
    buffer_storages: RwLock<Vec<Mutex<GapStorage>>>,
}

impl<'g, 's> GapTrackingListener<'g, 's> {
    pub fn new(graph: &'g PositionGraph, gap_storage: &'s mut GapStorage) -> Self {
        assert_eq!(gap_storage.size(), 0);
        Self {
            graph,
            gap_storage: Mutex::new(gap_storage),
            buffer_storages: RwLock::new(Vec::new()),
        }
    }

    fn infer_gaps(
        &self,
        read: &impl GapRead,
        mapping: &MappingPath<EdgeId>,
    ) -> Vec<GapDescription> {
        assert!(!mapping.empty());
        let mut gaps = Vec::new();
        let k = self.graph.master().k() as usize;
        let condition = TerminalVertexCondition;
        for i in 0..mapping.size() - 1 {
            let first = mapping.edge_at(i);
            let second = mapping.edge_at(i + 1);
            if first == second
                || first == self.graph.conjugate_edge(second)
                || first == self.graph.conjugate_edge(first)
                || second == self.graph.conjugate_edge(second)
                || !condition.check(self.graph, self.graph.edge_end(first))
                || !condition.check(self.graph, self.graph.edge_start(second))
            {
                continue;
            }

            let first_range = mapping.mapping_at(i);
            let second_range = mapping.mapping_at(i + 1);
            let gap = create_gap_info_try_fix_overlap(
                self.graph,
                read,
                first_range.initial_range.end_pos + k,
                second_range.initial_range.start_pos,
                first,
                first_range.mapped_range.end_pos,
                second,
                second_range.mapped_range.start_pos,
            );
            if gap != GapDescription::default() {
                gaps.push(gap);
            }
        }
        gaps
    }

    fn inner_process_read(
        &self,
        thread_index: usize,
        read: &impl GapRead,
        mapping: &MappingPath<EdgeId>,
    ) {
        if mapping.empty() {
            return;
        }
        let gaps = self.infer_gaps(read, mapping);
        let buffers = self
            .buffer_storages
            .read()
            .expect("gap buffer list is available");
        let mut storage = buffers[thread_index]
            .lock()
            .expect("gap buffer is available");
        for gap in gaps {
            storage.add_gap(self.graph, gap);
        }
    }
}

impl SequenceMapperListener for GapTrackingListener<'_, '_> {
    fn start_process_library(&self, threads_count: usize) {
        let template = self
            .gap_storage
            .lock()
            .expect("gap storage is available")
            .clone();
        *self
            .buffer_storages
            .write()
            .expect("gap buffer list is available") = (0..threads_count)
            .map(|_| Mutex::new(template.clone()))
            .collect();
    }

    fn stop_process_library(&self) {
        let count = self
            .buffer_storages
            .read()
            .expect("gap buffer list is available")
            .len();
        for index in 0..count {
            self.merge_buffer(index);
        }
        self.buffer_storages
            .write()
            .expect("gap buffer list is available")
            .clear();
    }

    fn merge_buffer(&self, thread_index: usize) {
        let buffers = self
            .buffer_storages
            .read()
            .expect("gap buffer list is available");
        let mut storage = buffers[thread_index]
            .lock()
            .expect("gap buffer is available");
        self.gap_storage
            .lock()
            .expect("gap storage is available")
            .add_storage(&storage);
        storage.clear();
    }

    fn process_single_read(
        &self,
        thread_index: usize,
        read: &SingleRead,
        mapping: &MappingPath<EdgeId>,
    ) {
        self.inner_process_read(thread_index, read, mapping);
    }

    fn process_single_read_seq(
        &self,
        thread_index: usize,
        read: &SingleReadSeq,
        mapping: &MappingPath<EdgeId>,
    ) {
        self.inner_process_read(thread_index, read, mapping);
    }
}

pub fn close_gaps(
    pack: &mut GraphPack,
    long_reads: bool,
    storage: &GapStorage,
    min_weight: usize,
    pb: PacbioProcessor,
    thread_count: usize,
    library_count: usize,
) -> io::Result<()> {
    let consensus = |gap_sequences: &[String], config: &PacbioProcessor| {
        if long_reads {
            spoa_consensus(gap_sequences, config)
        } else {
            Ok(trivial_consensus(
                gap_sequences,
                config.max_contigs_gap_length,
            ))
        }
    };
    let closer = HybridGapCloser::new(storage, min_weight, consensus, pb, 20);
    let replacements = closer.close(&mut pack.graph, thread_count)?;
    for paths in &mut pack.long_reads.as_mut_slice()[..library_count] {
        paths.replace_edges(&replacements);
    }
    Ok(())
}

pub fn is_nontrivial_alignment(paths: &[Vec<EdgeId>]) -> bool {
    paths.iter().any(|path| path.len() > 1)
}

pub fn get_reads_stream(library: &SequencingLibraryBase) -> io::Result<SingleStream> {
    let mut streams = SingleStreams::default();
    for file in library.single_reads() {
        let stream = SingleStream::new(FileReadStream::new(file, FileReadFlags::default())?);
        streams.push_back(SingleStream::new(FixingWrapper::new(stream)));
    }
    Ok(multifile_wrap(streams))
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PacbioBatchStats {
    pub longer_than_500: usize,
    pub aligned_long_reads: usize,
    pub nontrivial_long_reads: usize,
}

impl PacbioBatchStats {
    fn add(&mut self, other: Self) {
        self.longer_than_500 += other.longer_than_500;
        self.aligned_long_reads += other.aligned_long_reads;
        self.nontrivial_long_reads += other.nontrivial_long_reads;
    }
}

#[derive(Default)]
struct ReadBatch {
    paths: PathStorage,
    gaps: GapStorage,
    stats: StatsCounter,
    extracted: PacbioBatchStats,
}

pub struct PacbioAligner<'g, 's> {
    graph: &'g PositionGraph,
    galigner: &'s GAligner<'g>,
    path_storage: &'s mut PathStorage,
    gap_storage: &'s mut GapStorage,
    stats: StatsCounter,
    batch_stats: PacbioBatchStats,
    read_buffer_size: usize,
}

impl<'g, 's> PacbioAligner<'g, 's> {
    pub const DEFAULT_READ_BUFFER_SIZE: usize = 50_000;

    pub fn new(
        graph: &'g PositionGraph,
        galigner: &'s GAligner<'g>,
        path_storage: &'s mut PathStorage,
        gap_storage: &'s mut GapStorage,
        read_buffer_size: usize,
    ) -> Self {
        assert_eq!(path_storage.size(), 0);
        assert_eq!(gap_storage.size(), 0);
        assert!(read_buffer_size > 0);
        Self {
            graph,
            galigner,
            path_storage,
            gap_storage,
            stats: StatsCounter::default(),
            batch_stats: PacbioBatchStats::default(),
            read_buffer_size,
        }
    }

    fn process_read_chunk(
        graph: &PositionGraph,
        galigner: &GAligner<'_>,
        reads: &[SingleRead],
    ) -> ReadBatch {
        let mut batch = ReadBatch::default();
        for read in reads {
            let mapping = galigner.get_read_alignment(read);
            for gap in mapping.gaps {
                batch.gaps.add_gap(graph, gap);
            }
            for path in &mapping.edge_paths {
                batch.paths.add_path(graph, path, 1, true);
                *batch.stats.path_len_in_edges.entry(path.len()).or_default() += 1;
            }

            if read.size() > 500 {
                batch.extracted.longer_than_500 += 1;
                batch.extracted.aligned_long_reads += usize::from(!mapping.edge_paths.is_empty());
                batch.extracted.nontrivial_long_reads +=
                    usize::from(is_nontrivial_alignment(&mapping.edge_paths));
            }
        }
        batch
    }

    fn add_batch(&mut self, batch: ReadBatch) {
        self.path_storage.add_storage(&batch.paths);
        self.gap_storage.add_storage(&batch.gaps);
        self.stats.add_storage(&batch.stats);
        self.batch_stats.add(batch.extracted);
    }

    fn process_reads_batch(&mut self, reads: &[SingleRead], thread_count: usize) {
        let workers = thread_count.max(1).min(reads.len());
        if workers <= 1 {
            self.add_batch(Self::process_read_chunk(self.graph, self.galigner, reads));
            return;
        }
        let graph = self.graph;
        let galigner = self.galigner;
        thread::scope(|scope| {
            let chunk_size = reads.len().div_ceil(workers);
            let tasks: Vec<_> = reads
                .chunks(chunk_size)
                .map(|chunk| scope.spawn(move || Self::process_read_chunk(graph, galigner, chunk)))
                .collect();
            for task in tasks {
                self.add_batch(
                    task.join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic)),
                );
            }
        });
    }

    pub fn run(&mut self, reads: &mut SingleStream, thread_count: usize) -> io::Result<()> {
        while !reads.eof() {
            let mut buffer = Vec::with_capacity(self.read_buffer_size);
            while buffer.len() < self.read_buffer_size && !reads.eof() {
                let mut read = SingleRead::default();
                reads.read(&mut read)?;
                buffer.push(read);
            }
            self.process_reads_batch(&buffer, thread_count);
        }
        Ok(())
    }

    pub fn stats(&self) -> &StatsCounter {
        &self.stats
    }

    pub fn batch_stats(&self) -> PacbioBatchStats {
        self.batch_stats
    }
}

pub fn pacbio_align_library(
    graph: &Graph,
    library: &SequencingLibraryBase,
    path_storage: &mut PathStorage,
    gap_storage: &mut GapStorage,
    thread_count: usize,
    pb: PacbioProcessor,
) -> io::Result<()> {
    pacbio_align_library_with_aligner(
        graph,
        library,
        path_storage,
        gap_storage,
        thread_count,
        pb,
        GraphAligner::default(),
    )
}

pub fn pacbio_align_library_with_aligner(
    graph: &Graph,
    library: &SequencingLibraryBase,
    path_storage: &mut PathStorage,
    gap_storage: &mut GapStorage,
    thread_count: usize,
    pb: PacbioProcessor,
    graph_aligner: GraphAligner,
) -> io::Result<()> {
    let mode = if library.library_type() == LibraryType::PacBioReads {
        AlignmentMode::PacBio
    } else {
        AlignmentMode::Ont2D
    };
    let galigner = GAligner::with_aligner(graph, pb, mode, graph_aligner)?;
    let mut aligner = PacbioAligner::new(
        graph,
        &galigner,
        path_storage,
        gap_storage,
        PacbioAligner::DEFAULT_READ_BUFFER_SIZE,
    );
    let mut stream = get_reads_stream(library)?;
    let aligned = aligner.run(&mut stream, thread_count);
    aligned.and(stream.close())
}

pub fn should_align_with_pacbio_aligner(library_type: LibraryType) -> bool {
    matches!(
        library_type,
        LibraryType::UntrustedContigs
            | LibraryType::PacBioReads
            | LibraryType::SangerReads
            | LibraryType::NanoporeReads
            | LibraryType::FlRnaReads
    )
}

pub struct HybridLibrariesAligning {
    pb: PacbioProcessor,
    trusted_config: TrustedAlignerConfig,
}

impl HybridLibrariesAligning {
    pub fn from_info(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut pb = PacbioProcessor::default();
        let settings = base.child("pacbio_processor").ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "missing pacbio_processor configuration",
            )
        })?;
        pb.load(settings)?;
        for overlay in overlays {
            if let Some(settings) = overlay.child("pacbio_processor") {
                pb.load(settings)?;
            }
        }
        Ok(Self {
            pb,
            trusted_config: TrustedAlignerConfig::load(base, overlays)?,
        })
    }

    fn align_with_basic_mapper(
        &self,
        context: &mut AssemblyContext,
        index: usize,
        gap_storage: &mut GapStorage,
    ) -> io::Result<()> {
        let pack = &mut context.pack;
        ensure_basic_mapping(pack, !context.launch.frugal)?;
        let library = &mut context.launch.dataset.reads.libraries_mut()[index];
        let aligned = (|| {
            let mut streams =
                single_easy_readers(library, false, false, false, FileReadFlags::default())?;
            let mapper =
                BasicSequenceMapper::new(&pack.graph, &pack.edge_index, &pack.kmer_mapper, true);
            let gap_listener = GapTrackingListener::new(&pack.graph, gap_storage);
            let read_mapper = LongReadMapper::with_config(
                &pack.graph,
                &mut pack.long_reads[index],
                &mut pack.trusted_paths[index],
                library.library_type(),
                self.trusted_config,
            );
            let mut notifier = SequenceMapperNotifier::new(1);
            notifier.subscribe(&gap_listener, 0)?;
            notifier.subscribe(&read_mapper, 0)?;
            notifier.process_library(&mut streams, &mapper, context.launch.max_threads)
        })();
        detach_edge_index(pack);
        aligned?;
        library.data_mut().single_reads_mapped = true;
        Ok(())
    }
}

impl AssemblyStage<AssemblyContext> for HybridLibrariesAligning {
    fn name(&self) -> &str {
        "Hybrid Aligning"
    }

    fn id(&self) -> &str {
        "hybrid_aligning"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _started_from: Option<&str>,
        saves_policy: &SavesPolicy,
    ) -> io::Result<()> {
        let additional_saves = saves_policy.enabled_checkpoints(self.id());
        let library_count = context.launch.dataset.reads.lib_count();
        let mut traversal = VecDeque::new();
        for (index, library) in context.launch.dataset.reads.libraries().iter().enumerate() {
            if library.library_type() == LibraryType::TrustedContigs {
                traversal.push_back(index);
            } else {
                traversal.push_front(index);
            }
        }

        for index in traversal {
            let library = &context.launch.dataset.reads.libraries()[index];
            if !library.is_hybrid_lib() {
                continue;
            }

            let library_type = library.library_type();
            let is_long_read_library = library.is_long_read_lib();
            let is_fl_library = library.is_fl_lib();
            let thread_count = context.launch.max_threads;
            let mut gaps = GapStorage::new();
            if should_align_with_pacbio_aligner(library_type) {
                pacbio_align_library_with_aligner(
                    &context.pack.graph,
                    library,
                    &mut context.pack.long_reads[index],
                    &mut gaps,
                    thread_count,
                    self.pb,
                    context.launch.graph_aligner,
                )?;
            } else {
                self.align_with_basic_mapper(context, index, &mut gaps)?;
            }

            if additional_saves {
                let saves_dir = &context.launch.output_saves;
                fs::create_dir_all(saves_dir)?;
                context.pack.long_reads[index].dump_to_file_with_stats(
                    &context.pack.graph,
                    &saves_dir.join("long_reads_before_rep.mpr"),
                    &BTreeMap::new(),
                    usize::from(is_long_read_library),
                    true,
                )?;
                gaps.dump_to_file(&context.pack.graph, &saves_dir.join("gaps.mpr"))?;
            }

            if library_type != LibraryType::TrustedContigs
                && (self.pb.enable_gap_closing || (self.pb.enable_fl_gap_closing && is_fl_library))
            {
                let min_weight = if is_long_read_library {
                    self.pb.pacbio_min_gap_quantity
                } else {
                    self.pb.contigs_min_gap_quantity
                };
                gaps.prepare_gaps_for_closure(&context.pack.graph, min_weight, 500);
                close_gaps(
                    &mut context.pack,
                    is_long_read_library,
                    &gaps,
                    min_weight,
                    self.pb,
                    thread_count,
                    library_count,
                )?;
            }
        }
        context.print_detail(InfoPrinterPos::FinalGapClosed)
    }
}
