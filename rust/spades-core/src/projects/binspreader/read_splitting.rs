// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeSet,
    io,
    path::Path,
    sync::{Mutex, RwLock},
};

use crate::common::{
    alignment::{
        kmer_sequence_mapper::ShortKmerReadMapper,
        sequence_mapper_notifier::{SequenceMapperListener, SequenceMapperNotifier},
    },
    assembly_graph::{
        core::graph::{EdgeId, Graph},
        paths::mapping_path::MappingPath,
    },
    io::{
        dataset_support::read_converter::{
            ReadConverter, SequencingLibraryT, paired_binary_readers,
        },
        reads::{
            file_read_flags::FileReadFlags, osequencestream::OFastqPairedStream,
            paired_read::PairedReadSeq,
        },
    },
};

use super::{
    binning::{Binning, SoftBinsAssignment},
    binning_assignment_strategy::BinningAssignmentStrategy,
};

struct ReadBuffers {
    binned: Vec<Vec<PairedReadSeq>>,
    unbinned: Vec<PairedReadSeq>,
}

struct Outputs {
    binned: Vec<OFastqPairedStream>,
    unbinned: OFastqPairedStream,
}

struct ReadsPathsToComponentsListener<'a, 'g> {
    buffers: RwLock<Vec<Mutex<ReadBuffers>>>,
    outputs: Mutex<Outputs>,
    error: Mutex<Option<io::Error>>,
    binning: &'a Binning<'g>,
    soft_edge_labels: &'a SoftBinsAssignment,
    assignment_strategy: &'a dyn BinningAssignmentStrategy,
}

impl ReadsPathsToComponentsListener<'_, '_> {
    fn merge(&self, thread_index: usize) -> io::Result<()> {
        let buffers = self.buffers.read().unwrap();
        let mut reads = buffers[thread_index].lock().unwrap();
        let mut outputs = self.outputs.lock().unwrap();
        for (reads, writer) in reads.binned.iter_mut().zip(&mut outputs.binned) {
            for pair in reads.drain(..) {
                writer.write(&pair)?;
            }
        }
        for pair in reads.unbinned.drain(..) {
            outputs.unbinned.write(&pair)?;
        }
        Ok(())
    }

    fn finish(self) -> io::Result<()> {
        if let Some(error) = self.error.into_inner().unwrap() {
            return Err(error);
        }
        let outputs = self.outputs.into_inner().unwrap();
        for writer in outputs.binned {
            writer.close()?;
        }
        outputs.unbinned.close()
    }
}

impl SequenceMapperListener for ReadsPathsToComponentsListener<'_, '_> {
    fn start_process_library(&self, threads: usize) {
        let count = self.binning.bins().len();
        *self.buffers.write().unwrap() = (0..threads)
            .map(|_| {
                Mutex::new(ReadBuffers {
                    binned: vec![Vec::new(); count],
                    unbinned: Vec::new(),
                })
            })
            .collect();
    }

    fn merge_buffer(&self, thread_index: usize) {
        if let Err(error) = self.merge(thread_index) {
            self.error.lock().unwrap().get_or_insert(error);
        }
    }

    fn process_paired_read_seq(
        &self,
        thread_index: usize,
        read: &PairedReadSeq,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        let buffers = self.buffers.read().unwrap();
        let mut reads = buffers[thread_index].lock().unwrap();
        if first.empty() || second.empty() {
            reads.unbinned.push(read.clone());
            return;
        }

        let bins: BTreeSet<_> = [first, second]
            .into_iter()
            .flat_map(|path| {
                self.assignment_strategy.choose_major_bins_for_path(
                    path.simple_path(),
                    self.soft_edge_labels,
                    self.binning,
                )
            })
            .collect();
        for bin in bins {
            reads.binned[bin].push(read.clone());
        }
    }
}

pub fn split_and_write_reads(
    graph: &Graph,
    library: &mut SequencingLibraryT,
    binning: &Binning<'_>,
    soft_edge_labels: &SoftBinsAssignment,
    assignment_strategy: &dyn BinningAssignmentStrategy,
    work_dir: &Path,
    prefix: &Path,
    threads: usize,
    _bin_weight_threshold: f64,
) -> io::Result<()> {
    if !ReadConverter::load_lib_if_exists(library)? {
        ReadConverter::convert_to_binary_with_threads(
            library,
            FileReadFlags::default(),
            None,
            threads,
        )?;
    }

    let open_output = |name: &str| {
        OFastqPairedStream::new(
            prefix.join(format!("{name}_1.fastq")),
            prefix.join(format!("{name}_2.fastq")),
            library.orientation(),
        )
    };
    let unbinned = open_output("unbinned")?;
    let binned = (0..binning.bins().len())
        .map(|bin| open_output(&binning.bin_labels()[&bin].replace('/', "_")))
        .collect::<io::Result<_>>()?;

    let listener = ReadsPathsToComponentsListener {
        buffers: RwLock::default(),
        outputs: Mutex::new(Outputs { binned, unbinned }),
        error: Mutex::default(),
        binning,
        soft_edge_labels,
        assignment_strategy,
    };
    let mapper = ShortKmerReadMapper::new(
        graph.view().core(),
        work_dir,
        ShortKmerReadMapper::DEFAULT_K,
        ShortKmerReadMapper::DEFAULT_MIN_OCC,
    )?;
    let mut streams = paired_binary_readers(library, false, 0, true, threads)?;
    let mut notifier = SequenceMapperNotifier::new(1);
    notifier.subscribe(&listener, 0)?;
    notifier.process_library(&mut streams, &mapper, threads)?;
    drop(notifier);
    listener.finish()
}
