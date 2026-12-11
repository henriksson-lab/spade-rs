// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::PathBuf, thread};

use crate::{
    common::{
        io::{
            kmers::kmer_iterator::read_owned_kmer_iterators,
            reads::read_stream_vector::ReadStreamList,
        },
        kmer_index::{
            extension_index::{
                kmer_extension_index::DeBruijnExtensionIndex,
                kmer_extension_index_builder::DeBruijnExtensionIndexBuilder,
            },
            kmer_mph::{
                boophf::Boophf,
                kmer_index::KmerIndex,
                kmer_index_builder::{KmerCounter, KmerDiskCounter, KmerDiskStorage},
                kmer_splitters::{
                    DeBruijnKmerKmerSplitter, DeBruijnReadKmerSplitter, SplitterRead,
                },
            },
            ph_map::storing_traits::{DefaultStoring, StoringTypeFilter},
        },
        sequence::rtseq::RtSeq,
        utils::filesystem::temporary::{TmpDir, acquire_temp_file},
    },
    projects::hpcspades::mpi::{
        kmer_index::kmer_mph::kmer_index_builder_mpi::KmerIndexBuilderMpi,
        pipeline::partask_mpi::World,
    },
};

use super::kmer_storage_mpi::{merge_kmer_storages, shared_bucket_paths};

type CanonicalFilter = StoringTypeFilter<DefaultStoring>;

/// Counts canonical (k+1)-mers from the reader lanes assigned to this rank.
/// Each rank receives the same list of stream positions and opens its own
/// readers. The merged storage is returned on rank zero.
pub fn count_kpomers_mpi<R: SplitterRead>(
    world: &World,
    workdir: TmpDir,
    k: usize,
    streams: &mut ReadStreamList<'_, R>,
    threads: usize,
    read_buffer_size: usize,
) -> io::Result<KmerDiskStorage<RtSeq>> {
    let source_k = world.agree(
        k.checked_add(1)
            .filter(|&value| value <= RtSeq::MAX_SIZE)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid MPI k-mer length")),
    )?;
    let threads = threads.max(1);
    let buckets = world.agree(
        threads
            .checked_mul(10)
            .ok_or_else(|| io::Error::other("MPI bucket count overflow")),
    )?;
    let local_count = world.execute_on_subset(streams, |local_streams| {
        if local_streams.is_empty() {
            return Ok(None);
        }
        let local_threads = threads.min(local_streams.size());
        let splitter = DeBruijnReadKmerSplitter::new(
            workdir.clone(),
            source_k,
            local_streams,
            read_buffer_size,
            CanonicalFilter::default(),
        );
        KmerDiskCounter::new(workdir.clone(), splitter)
            .and_then(|mut counter| counter.count(buckets, local_threads))
            .map(Some)
    })?;
    let merged = merge_kmer_storages(
        world,
        workdir,
        local_count.as_ref(),
        source_k as u32,
        buckets,
        threads,
    )?;
    world.agree(if world.master() {
        merged.total_kmers().and_then(|count| {
            if count == 0 {
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "no k-mers were extracted from reads",
                ))
            } else {
                Ok(())
            }
        })
    } else {
        Ok(())
    })?;
    Ok(merged)
}

pub struct DeBruijnExtensionIndexBuilderMpi<'a> {
    world: &'a World,
}

impl<'a> DeBruijnExtensionIndexBuilderMpi<'a> {
    pub fn new(world: &'a World) -> Self {
        Self { world }
    }

    pub fn build_extension_index_from_stream<R: SplitterRead>(
        &self,
        workdir: TmpDir,
        k: usize,
        streams: &mut ReadStreamList<'_, R>,
        threads: usize,
        read_buffer_size: usize,
    ) -> io::Result<(DeBruijnExtensionIndex<Boophf>, KmerDiskStorage<RtSeq>)> {
        let kpomers = count_kpomers_mpi(
            self.world,
            workdir.clone(),
            k,
            streams,
            threads,
            read_buffer_size,
        )?;
        let index = self.build_extension_index_from_kpomers_mpi(
            workdir,
            k,
            &kpomers,
            threads,
            read_buffer_size,
        )?;
        Ok((index, kpomers))
    }

    /// Build and reduce the extension masks using the shared rank-zero (k+1)-mer storage.
    pub fn build_extension_index_from_kpomers_mpi(
        &self,
        workdir: TmpDir,
        k: usize,
        kpomers: &KmerDiskStorage<RtSeq>,
        threads: usize,
        read_buffer_size: usize,
    ) -> io::Result<DeBruijnExtensionIndex<Boophf>> {
        let world = self.world;
        let (source_k, paths) = shared_bucket_paths(world, kpomers)?;
        world.agree(
            if k.checked_add(1) != Some(source_k as usize) || paths.is_empty() || k == 0 {
                Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid MPI extension index storage",
                ))
            } else {
                Ok(())
            },
        )?;
        let threads = threads.max(1);
        let assigned: Vec<_> = world
            .chunks_rr(paths.len())
            .map(|bucket| &paths[bucket])
            .collect();
        let local = (|| {
            if assigned.is_empty() {
                return Ok(None);
            }
            let mut splitter = DeBruijnKmerKmerSplitter::<CanonicalFilter, _>::new(
                workdir.clone(),
                k,
                source_k as usize,
                true,
                read_buffer_size,
            );
            for path in &assigned {
                for reader in read_owned_kmer_iterators::<RtSeq>(path, source_k as usize, 1)? {
                    splitter.add_kmers(reader);
                }
            }
            let mut counter = KmerDiskCounter::new(workdir.clone(), splitter)?;
            counter
                .count(paths.len(), threads.min(assigned.len()))
                .map(Some)
        })();
        let local = world.agree(local)?;
        let mut storage = merge_kmer_storages(
            world,
            workdir,
            local.as_ref(),
            k as u32,
            paths.len(),
            threads,
        )?;
        drop(local);

        let mut phm = KmerIndex::new();
        KmerIndexBuilderMpi::new(world, threads).build_index_mpi(&mut phm, &mut storage, true)?;
        let mut file_path = world.agree(if world.master() {
            storage
                .final_kmers()
                .and_then(|file| std::path::absolute(file.path()))
        } else {
            Ok(PathBuf::new())
        })?;
        world.broadcast(&mut file_path, 0)?;

        let keys = world.agree(if world.master() {
            storage.final_kmers()
        } else {
            std::fs::metadata(&file_path)
                .and_then(|_| acquire_temp_file(file_path, None))
                .and_then(|file| {
                    file.release()?;
                    Ok(file)
                })
        })?;
        let mut index = world.agree(DeBruijnExtensionIndex::new(k, phm, keys))?;

        let chunk_size = assigned.len().div_ceil(threads).max(1);
        let local = thread::scope(|scope| {
            let jobs: Vec<_> = assigned
                .chunks(chunk_size)
                .map(|paths| {
                    let index = &index;
                    scope.spawn(move || {
                        for path in paths {
                            for mut reader in
                                read_owned_kmer_iterators::<RtSeq>(path, source_k as usize, 1)?
                            {
                                DeBruijnExtensionIndexBuilder
                                    .fill_extensions_from_index(&mut reader, index)?;
                            }
                        }
                        Ok::<_, io::Error>(())
                    })
                })
                .collect();
            for job in jobs {
                job.join()
                    .map_err(|_| io::Error::other("MPI extension filling panicked"))??;
            }
            Ok(())
        });
        world.agree(local)?;
        let mut masks: Vec<_> = index
            .raw_data()
            .iter()
            .map(|value| value.get_mask())
            .collect();
        world.allreduce_or(&mut masks)?;
        index.or_raw(&masks);
        Ok(index)
    }
}
