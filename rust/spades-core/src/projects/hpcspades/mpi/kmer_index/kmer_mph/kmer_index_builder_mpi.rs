// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::PathBuf, thread};

use crate::common::{
    io::kmers::{kmer_iterator::RawKmerWord, mmapped_reader::MmappedRecordArrayReader},
    kmer_index::kmer_mph::{
        boophf::Boophf,
        kmer_index::{KmerIndex, MphfBackend},
        kmer_index_builder::KmerDiskStorage,
    },
};

use crate::projects::hpcspades::mpi::pipeline::partask_mpi::World;

pub struct KmerIndexBuilderMpi<'a> {
    world: &'a World,
    threads: usize,
}

impl<'a> KmerIndexBuilderMpi<'a> {
    pub fn new(world: &'a World, threads: usize) -> Self {
        Self {
            world,
            threads: threads.max(1),
        }
    }

    /// Builds independently owned BooPHF segments from the disk buckets.
    ///
    /// Rank zero supplies the storage. The bucket files must remain available
    /// on the shared filesystem until the method has returned on all ranks.
    pub fn build_index_mpi<K: RawKmerWord>(
        &self,
        output: &mut KmerIndex<K, Boophf>,
        storage: &mut KmerDiskStorage<K>,
        save_final: bool,
    ) -> io::Result<usize> {
        let world = self.world;
        let mut paths = world.agree(if world.master() {
            if storage.segment_policy().num_segments() != storage.num_buckets()
                || storage.num_buckets() == 0
            {
                Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "MPI k-mer storage requires one bucket per segment",
                ))
            } else {
                (0..storage.num_buckets())
                    .map(|bucket| std::path::absolute(storage.bucket_file(bucket)?.path()))
                    .collect::<io::Result<Vec<PathBuf>>>()
            }
        } else {
            Ok(Vec::new())
        })?;
        let mut k = if world.master() { storage.k() } else { 0 };
        world.broadcast(&mut k, 0)?;
        world.broadcast(&mut paths, 0)?;

        let width = K::word_count(k as usize);
        let local: Vec<_> = world
            .chunks_rr(paths.len())
            .map(|index| &paths[index])
            .collect();
        let group_size = local.len().div_ceil(self.threads).max(1);
        let local = thread::scope(|scope| {
            let workers: Vec<_> = local
                .chunks(group_size)
                .map(|paths| {
                    scope.spawn(move || {
                        paths
                            .iter()
                            .map(|path| {
                                let bucket = MmappedRecordArrayReader::<K::Word>::read_owned(
                                    path, width, false, 0, 0,
                                )?;
                                Boophf::build(bucket.data(), width)
                            })
                            .collect::<io::Result<Vec<_>>>()
                    })
                })
                .collect();
            let mut segments = Vec::with_capacity(local.len());
            for worker in workers {
                segments.extend(
                    worker
                        .join()
                        .map_err(|_| io::Error::other("MPI index builder panicked"))??,
                );
            }
            Ok(segments)
        });
        let mut local = world.agree(local)?.into_iter();
        let mut segments = Vec::with_capacity(paths.len());
        let mut starts = Vec::with_capacity(paths.len() + 1);
        let mut total = 0_usize;
        starts.push(total);
        for sequence in 0..paths.len() {
            let rank = sequence % world.world_size();
            let mut owned_segment = (world.world_rank() == rank).then(|| {
                local
                    .next()
                    .expect("local MPI segments are in bucket order")
            });
            let mut bytes = Vec::new();
            world.agree(
                owned_segment
                    .as_ref()
                    .map_or(Ok(()), |segment| segment.save(&mut bytes)),
            )?;
            world.broadcast_bytes(&mut bytes, rank)?;
            let segment = world.agree(match owned_segment.take() {
                Some(segment) => Ok(segment),
                None => Boophf::load(&mut bytes.as_slice()),
            })?;
            total = total.checked_add(segment.size()).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "MPI k-mer bucket offsets overflow",
                )
            })?;
            starts.push(total);
            segments.push(segment);
        }
        let index = world.agree(KmerIndex::from_segments(segments, starts))?;
        let merged = if world.master() && save_final {
            storage.merge()
        } else {
            Ok(())
        };
        world.agree(merged)?;
        *output = index;
        Ok(total)
    }
}
