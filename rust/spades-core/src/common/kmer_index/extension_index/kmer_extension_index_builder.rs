// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, thread};

use super::kmer_extension_index::DeBruijnExtensionIndex;
use crate::common::io::{
    kmers::kmer_iterator::RawKmerIterator,
    reads::{read_stream::ReadStream, read_stream_vector::ReadStreamList},
};
use crate::common::kmer_index::{
    kmer_mph::{
        boophf::Boophf,
        kmer_index::{KmerIndex, MphfBackend},
        kmer_index_builder::{KmerCounter, KmerDiskCounter, KmerDiskStorage, KmerIndexBuilder},
        kmer_splitters::{DeBruijnKmerKmerSplitter, DeBruijnReadKmerSplitter, SplitterRead},
    },
    ph_map::storing_traits::{DefaultStoring, StoringTypeFilter},
};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::utils::filesystem::temporary::TmpDir;

pub struct DeBruijnExtensionIndexBuilder;

type CanonicalFilter = StoringTypeFilter<DefaultStoring>;

pub(crate) fn count_kpomers<R: SplitterRead>(
    workdir: TmpDir,
    k: usize,
    streams: &mut ReadStreamList<'_, R>,
    read_buffer_size: usize,
) -> io::Result<KmerDiskStorage<RtSeq>> {
    let nthreads = streams.size();
    let num_buckets = nthreads
        .checked_mul(10)
        .ok_or_else(|| io::Error::other("k-mer bucket count overflow"))?;
    let splitter = DeBruijnReadKmerSplitter::new(
        workdir.clone(),
        k + 1,
        streams,
        read_buffer_size,
        CanonicalFilter::default(),
    );
    KmerDiskCounter::new(workdir, splitter)?.count(num_buckets, nthreads)
}

impl DeBruijnExtensionIndexBuilder {
    pub fn fill_extensions_from_stream<R: SplitterRead, M: MphfBackend>(
        &self,
        stream: &mut ReadStream<'_, R>,
        index: &DeBruijnExtensionIndex<M>,
    ) -> io::Result<()> {
        let k = index.k();
        let mut read = R::default();
        while !stream.eof() {
            stream.read(&mut read)?;
            let sequence = read.sequence();
            if sequence.size() < k + 1 {
                continue;
            }
            let mut key = index.construct_kwh(RtSeq::from_sequence(k, &sequence, 0));
            for i in k..sequence.size() {
                let next = sequence.get(i);
                let previous = key.get(0);
                index.add_outgoing(&key, next);
                key <<= next;
                index.add_incoming(&key, previous);
            }
        }
        Ok(())
    }

    pub fn fill_extensions_from_index<M: MphfBackend>(
        &self,
        reader: &mut RawKmerIterator<RtSeq>,
        index: &DeBruijnExtensionIndex<M>,
    ) -> io::Result<()> {
        let k = index.k();
        while let Some(words) = reader.next_record()? {
            let kpomer = RtSeq::from_const_data(k + 1, words);
            let start = RtSeq::from_runtime_seq(k, &kpomer);
            let end = RtSeq::from_runtime_seq(k, &(kpomer << 0));
            index.add_outgoing(&index.construct_kwh(start), kpomer.get(k));
            index.add_incoming(&index.construct_kwh(end), kpomer.get(0));
        }
        Ok(())
    }

    pub fn build_extension_index_from_stream<R: SplitterRead>(
        &self,
        workdir: TmpDir,
        k: usize,
        streams: &mut ReadStreamList<'_, R>,
        read_buffer_size: usize,
    ) -> io::Result<(DeBruijnExtensionIndex<Boophf>, KmerDiskStorage<RtSeq>)> {
        let nthreads = streams.size();
        let kpomers = count_kpomers(workdir.clone(), k, streams, read_buffer_size)?;
        let index = self.build_extension_index_from_kpomers(
            workdir,
            k,
            &kpomers,
            nthreads,
            read_buffer_size,
        )?;
        Ok((index, kpomers))
    }

    pub fn build_extension_index_from_kpomers(
        &self,
        workdir: TmpDir,
        k: usize,
        kpomers: &KmerDiskStorage<RtSeq>,
        nthreads: usize,
        read_buffer_size: usize,
    ) -> io::Result<DeBruijnExtensionIndex<Boophf>> {
        if kpomers.k() as usize != k + 1 || nthreads == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected (k+1)-mer storage and at least one worker",
            ));
        }
        let mut splitter = DeBruijnKmerKmerSplitter::<CanonicalFilter, _>::new(
            workdir.clone(),
            k,
            k + 1,
            true,
            read_buffer_size,
        );
        for bucket in 0..kpomers.num_buckets() {
            splitter.add_kmers(kpomers.bucket_begin(bucket)?);
        }
        let mut counter = KmerDiskCounter::new(workdir, splitter)?;
        let mut phm = KmerIndex::new();
        let index = {
            let _scope = crate::common::utils::perf::serial_time_trace::scope(
                "PerfectHashMapBuilder::BuildIndex<Counter>",
                "",
            );
            let storage = KmerIndexBuilder::with_buckets(kpomers.num_buckets(), nthreads)
                .build_index_from_counter(&mut phm, &mut counter, true)?;
            DeBruijnExtensionIndex::new(k, phm, storage.final_kmers()?)?
        };

        let buckets_per_worker = kpomers.num_buckets().div_ceil(nthreads).max(1);
        thread::scope(|scope| {
            let tasks: Vec<_> = (0..kpomers.num_buckets())
                .step_by(buckets_per_worker)
                .map(|start| {
                    let index = &index;
                    scope.spawn(move || {
                        for bucket in start..(start + buckets_per_worker).min(kpomers.num_buckets())
                        {
                            self.fill_extensions_from_index(
                                &mut kpomers.bucket_begin(bucket)?,
                                index,
                            )?;
                        }
                        Ok::<_, io::Error>(())
                    })
                })
                .collect();
            for task in tasks {
                task.join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
            }
            Ok::<_, io::Error>(())
        })?;
        Ok(index)
    }
}
