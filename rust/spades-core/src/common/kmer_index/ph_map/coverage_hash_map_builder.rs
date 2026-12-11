// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
use std::thread;

use super::perfect_hash_map::{IndexWrapper, PerfectHashMap};
use super::storing_traits::{DefaultStoring, TrivialInverter};
use crate::common::assembly_graph::graph_support::coverage_filling::KmerCoverageLookup;
use crate::common::io::reads::{read_stream::ReadStream, read_stream_vector::ReadStreamList};
use crate::common::kmer_index::kmer_mph::{
    boophf::Boophf,
    kmer_index::KmerIndex,
    kmer_index_builder::{KmerDiskStorage, KmerIndexBuilder},
    kmer_splitters::SplitterRead,
};
use crate::common::sequence::rtseq::RtSeq;

pub type CoverageMap = PerfectHashMap<RtSeq, u32, Boophf, DefaultStoring>;

impl KmerCoverageLookup for CoverageMap {
    fn get_coverage(&self, kmer: &RtSeq) -> u32 {
        let key = self.construct_kwh(*kmer);
        self.get_value_with(&key, TrivialInverter::invert)
    }
}

pub struct CoverageHashMapBuilder;

impl CoverageHashMapBuilder {
    pub fn fill_coverage_from_stream<R: SplitterRead>(
        &self,
        stream: &mut ReadStream<'_, R>,
        index: &IndexWrapper<RtSeq, Boophf>,
        coverage: &[AtomicU32],
    ) -> io::Result<()> {
        let k = index.k() as usize;
        if k == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "k-mer coverage needs a positive k",
            ));
        }
        let mut read = R::default();
        while !stream.eof() {
            stream.read(&mut read)?;
            let sequence = read.sequence();
            if sequence.size() < k {
                continue;
            }
            let kmer = RtSeq::from_sequence(k, &sequence, 0) >> b'A';
            let mut key = index.construct_invertable_kwh(kmer);
            for i in k - 1..sequence.size() {
                key <<= sequence.get(i);
                if key.is_minimal() && index.valid(key.idx()) {
                    coverage[key.idx()].fetch_add(1, Relaxed);
                }
            }
        }
        Ok(())
    }

    pub fn build_index<R: SplitterRead>(
        &self,
        index: &mut CoverageMap,
        storage: &KmerDiskStorage<RtSeq>,
        streams: &mut ReadStreamList<'_, R>,
    ) -> io::Result<()> {
        if storage.k() != index.k() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "coverage k differs from bucket k",
            ));
        }
        {
            let _scope = crate::common::utils::perf::serial_time_trace::scope(
                "PerfectHashMapBuilder::BuildIndex<Storage>",
                "",
            );
            let mut phm = KmerIndex::new();
            KmerIndexBuilder::new(streams.size()).build_index(&mut phm, storage)?;
            index.install_index(phm);
        }
        streams.reset()?;
        let (index, coverage) = index.split_atomic_values();
        thread::scope(|scope| {
            let tasks: Vec<_> = streams
                .iter_mut()
                .map(|stream| {
                    scope.spawn(move || self.fill_coverage_from_stream(stream, index, coverage))
                })
                .collect();
            for task in tasks {
                task.join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
            }
            Ok(())
        })
    }
}
