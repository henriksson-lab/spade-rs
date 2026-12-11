// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::sync::{Mutex, RwLock};

use xxhash_rust::xxh3::{xxh3_64, xxh3_64_with_seed};

use crate::common::adt::bf::CountingBloomFilter;
use crate::common::adt::hll::Hll;
use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::alignment::sequence_mapper_notifier::{
    MapLibBase, SequenceMapperListener, prepare_mapping,
};
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::{EdgeId, GraphCore};
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::io::binary::Serializer;
use crate::common::io::dataset_support::dataset_readers::paired_easy_readers;
use crate::common::io::dataset_support::read_converter::{
    SequencingLibraryT, paired_binary_readers,
};
use crate::common::io::reads::file_read_flags::FileReadFlags;
use crate::common::io::reads::io_helper::BinaryPairedStreams;
use crate::common::io::reads::paired_read::{PairedRead, PairedReadSeq};

use super::insert_size_refiner::get_is_interval;
use super::is_counter::InsertSizeCounter;
use super::pair_info_filler::LatePairedIndexFiller;
use super::paired_info::UnclusteredPairedInfoIndex;
use super::paired_info_buffer::{EdgePair, conjugate_pair};
use super::weights::paired_read_count_weight;

pub type SequencingLib = SequencingLibraryT;
pub type PairedInfoFilter = CountingBloomFilter<EdgePair, 2>;
pub type PairedIndex = UnclusteredPairedInfoIndex;
pub type MapLibFuncT<'a> = dyn Fn(&dyn SequenceMapperListener, &dyn SequenceMapper, &mut BinaryPairedStreams) -> io::Result<()>
    + 'a;

fn edge_pair_bytes((first, second): EdgePair) -> [u8; 16] {
    let mut bytes = [0; 16];
    bytes[..8].copy_from_slice(&first.int_id().to_ne_bytes());
    bytes[8..].copy_from_slice(&second.int_id().to_ne_bytes());
    bytes
}

struct EdgePairCounterFiller {
    partial: RwLock<Vec<Mutex<Hll>>>,
    counter: Mutex<Hll>,
}

impl EdgePairCounterFiller {
    fn new() -> Self {
        Self {
            partial: RwLock::default(),
            counter: Mutex::new(Hll::new()),
        }
    }

    fn cardinality(&self) -> f64 {
        self.counter
            .lock()
            .expect("edge-pair cardinality")
            .cardinality()
    }

    fn process_paths(
        &self,
        thread: usize,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        let partial = self.partial.read().expect("edge-pair lanes");
        let mut lane = partial[thread].lock().expect("edge-pair lane");
        for (e1, _) in first {
            for (e2, _) in second {
                lane.add(xxh3_64(&edge_pair_bytes((e1, e2))));
            }
        }
    }
}

impl SequenceMapperListener for EdgePairCounterFiller {
    fn start_process_library(&self, threads: usize) {
        let mut partial = self.partial.write().expect("edge-pair lanes");
        self.counter.lock().expect("edge-pair cardinality").clear();
        *partial = (0..threads).map(|_| Mutex::new(Hll::new())).collect();
    }

    fn stop_process_library(&self) {
        self.partial.write().expect("edge-pair lanes").clear();
    }

    fn merge_buffer(&self, thread: usize) {
        let partial = self.partial.read().expect("edge-pair lanes");
        let mut lane = partial[thread].lock().expect("edge-pair lane");
        self.counter
            .lock()
            .expect("edge-pair cardinality")
            .merge(&lane);
        lane.clear();
    }

    fn process_paired_read(
        &self,
        thread: usize,
        _: &PairedRead,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_paths(thread, first, second);
    }

    fn process_paired_read_seq(
        &self,
        thread: usize,
        _: &PairedReadSeq,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_paths(thread, first, second);
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.counter
            .lock()
            .expect("edge-pair cardinality")
            .write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        let state = Hll::read(stream)?;
        *self.counter.lock().expect("edge-pair cardinality") = state;
        Ok(())
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let state = Hll::read(stream)?;
        self.counter
            .lock()
            .expect("edge-pair cardinality")
            .merge(&state);
        Ok(())
    }
}

pub fn collect_lib_information(
    graph: &Graph,
    process_libs: &dyn MapLibBase,
    mapper: &dyn SequenceMapper,
    edgepairs: &mut usize,
    reads: &mut SequencingLib,
    edge_length_threshold: usize,
    num_readers: usize,
) -> io::Result<bool> {
    let hist_counter = InsertSizeCounter::new(graph, edge_length_threshold, false);
    let pcounter = EdgePairCounterFiller::new();
    let streams = require_unmerged_reads(reads)
        .and_then(|()| paired_binary_readers(reads, false, 0, true, num_readers));
    let mut streams = prepare_mapping(process_libs, streams)?;
    process_libs.map_paired_seq(&[&hist_counter, &pcounter], mapper, &mut streams)?;

    let data = reads.data_mut();
    *edgepairs = pcounter.cardinality() as usize;
    if hist_counter.mapped() == 0 {
        return Ok(false);
    }

    let mut percentiles = Default::default();
    (data.mean_insert_size, data.insert_size_deviation) = hist_counter.find_mean(&mut percentiles);
    (data.median_insert_size, data.insert_size_mad) =
        hist_counter.find_median(&mut data.insert_size_distribution);
    if data.median_insert_size < f64::from(graph.k() + 2) {
        return Ok(false);
    }

    (
        data.insert_size_left_quantile,
        data.insert_size_right_quantile,
    ) = get_is_interval(0.8, &data.insert_size_distribution);
    Ok(!data.insert_size_distribution.is_empty())
}

pub fn fill_paired_index(
    graph: &Graph,
    process_lib: &dyn MapLibBase,
    mapper: &dyn SequenceMapper,
    reads: &SequencingLib,
    index: &mut PairedIndex,
    filter: Option<PairedInfoFilter>,
    filter_threshold: u32,
    round_threshold: u32,
    use_binary: bool,
    num_readers: usize,
) -> io::Result<()> {
    let data = reads.data();
    let weight = |pair: &EdgePair, first: &MappingRange, second: &MappingRange| match &filter {
        Some(filter) => {
            if filter.lookup(pair) > filter_threshold as usize {
                1.0
            } else {
                0.0
            }
        }
        None => paired_read_count_weight(pair, first, second),
    };

    let mut loaded = PairedIndex::new();
    {
        let filler = LatePairedIndexFiller::new(graph, weight, round_threshold, &mut loaded);
        let insert_size = data.mean_insert_size as usize;
        if use_binary {
            let streams = paired_binary_readers(reads, false, insert_size, true, num_readers);
            let mut streams = prepare_mapping(process_lib, streams)?;
            process_lib.map_paired_seq(&[&filler], mapper, &mut streams)?;
        } else {
            let streams = paired_easy_readers(
                reads,
                false,
                insert_size,
                false,
                true,
                FileReadFlags::default(),
            );
            let mut streams = prepare_mapping(process_lib, streams)?;
            process_lib.map_paired(&[&filler], mapper, &mut streams)?;
        }
    }
    *index = loaded;
    Ok(())
}

struct DeFilter<'g> {
    filter: RwLock<PairedInfoFilter>,
    graph: &'g GraphCore<DeBruijnDataMaster>,
}

impl DeFilter<'_> {
    fn process_paths(&self, first: &MappingPath<EdgeId>, second: &MappingPath<EdgeId>) {
        let filter = self.filter.read().expect("paired-info Bloom filter");
        for (e1, _) in first {
            for (e2, _) in second {
                filter.add(&(e1, e2));
                filter.add(&conjugate_pair(self.graph, (e1, e2)));
            }
        }
    }
}

impl SequenceMapperListener for DeFilter<'_> {
    fn process_paired_read(
        &self,
        _: usize,
        _: &PairedRead,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_paths(first, second);
    }

    fn process_paired_read_seq(
        &self,
        _: usize,
        _: &PairedReadSeq,
        first: &MappingPath<EdgeId>,
        second: &MappingPath<EdgeId>,
    ) {
        self.process_paths(first, second);
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.filter
            .read()
            .expect("paired-info Bloom filter")
            .write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        self.filter
            .write()
            .expect("paired-info Bloom filter")
            .read_into(stream)
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let remote = PairedInfoFilter::read(stream)?;
        self.filter
            .write()
            .expect("paired-info Bloom filter")
            .try_merge(&remote)
    }
}

fn require_unmerged_reads(reads: &SequencingLib) -> io::Result<()> {
    if reads.data().unmerged_read_length == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "unmerged read length is zero",
        ));
    }
    Ok(())
}

pub fn fill_edge_pair_filter(
    graph: &Graph,
    mapper: &dyn SequenceMapper,
    reads: &SequencingLib,
    edgepairs: usize,
    process_libs: &dyn MapLibBase,
    num_readers: usize,
) -> io::Result<PairedInfoFilter> {
    let inputs = (|| {
        require_unmerged_reads(reads)?;
        let cells = edgepairs
            .checked_mul(12)
            .filter(|&count| count != 0)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid estimated edge-pair count",
                )
            })?;
        let streams = paired_binary_readers(reads, false, 0, true, num_readers)?;
        Ok((cells, streams))
    })();
    let (cells, mut streams) = prepare_mapping(process_libs, inputs)?;
    let filter_counter = DeFilter {
        filter: RwLock::new(PairedInfoFilter::new(
            |pair, seed| xxh3_64_with_seed(&edge_pair_bytes(*pair), seed) as usize,
            cells,
            3,
        )),
        graph,
    };
    process_libs.map_paired_seq(&[&filter_counter], mapper, &mut streams)?;
    Ok(filter_counter
        .filter
        .into_inner()
        .expect("paired-info Bloom filter"))
}
