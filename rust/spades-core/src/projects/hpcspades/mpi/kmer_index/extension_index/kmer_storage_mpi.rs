// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
    thread,
};

use bytemuck::{cast_slice, cast_slice_mut};

use crate::{
    common::{
        io::kmers::kmer_iterator::RawKmerWord,
        kmer_index::kmer_mph::{
            kmer_buckets::KmerSegmentPolicy, kmer_index_builder::KmerDiskStorage,
        },
        sequence::{
            rtseq::RtSeq,
            seq_common::{MAX_TS, SeqElementType},
        },
        utils::filesystem::temporary::TmpDir,
    },
    projects::hpcspades::mpi::pipeline::partask_mpi::World,
};

pub(super) fn bucket_paths<K: RawKmerWord>(
    storage: &KmerDiskStorage<K>,
) -> io::Result<Vec<PathBuf>> {
    (0..storage.num_buckets())
        .map(|bucket| std::path::absolute(storage.bucket_file(bucket)?.path()))
        .collect()
}

pub(super) fn shared_bucket_paths<K: RawKmerWord>(
    world: &World,
    storage: &KmerDiskStorage<K>,
) -> io::Result<(u32, Vec<PathBuf>)> {
    let (mut k, mut paths) = world.agree(if world.master() {
        bucket_paths(storage).map(|paths| (storage.k(), paths))
    } else {
        Ok((0, Vec::new()))
    })?;
    world.broadcast(&mut k, 0)?;
    world.broadcast(&mut paths, 0)?;
    Ok((k, paths))
}

type Packed = [SeqElementType; MAX_TS];

struct BucketReader {
    reader: BufReader<File>,
    remaining: u64,
    width: usize,
}

impl BucketReader {
    fn open(path: &Path, width: usize) -> io::Result<Self> {
        let file = File::open(path)?;
        let bytes = file.metadata()?.len();
        let stride = (width * size_of::<SeqElementType>()) as u64;
        if bytes % stride != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "partial k-mer in MPI bucket",
            ));
        }
        Ok(Self {
            reader: BufReader::with_capacity(64 * 1024, file),
            remaining: bytes / stride,
            width,
        })
    }

    fn next_record(&mut self) -> io::Result<Option<Packed>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let mut words = [0; MAX_TS];
        self.reader
            .read_exact(cast_slice_mut(&mut words[..self.width]))?;
        self.remaining -= 1;
        Ok(Some(words))
    }
}

/// Merge one bucket from each rank in packed key order, emitting unique records.
fn merge_kmer_files(
    inputs: impl IntoIterator<Item = impl AsRef<Path>>,
    output: &Path,
    width: usize,
) -> io::Result<()> {
    let mut readers: Vec<_> = inputs
        .into_iter()
        .map(|path| BucketReader::open(path.as_ref(), width))
        .collect::<io::Result<_>>()?;
    let mut pending = BinaryHeap::with_capacity(readers.len());
    for (index, reader) in readers.iter_mut().enumerate() {
        if let Some(record) = reader.next_record()? {
            pending.push(Reverse((record, index)));
        }
    }

    let mut output = BufWriter::with_capacity(64 * 1024, File::create(output)?);
    let mut previous = None;
    while let Some(Reverse((record, index))) = pending.pop() {
        if previous != Some(record) {
            output.write_all(cast_slice(&record[..width]))?;
            previous = Some(record);
        }
        if let Some(next) = readers[index].next_record()? {
            if next < record {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "MPI bucket is not sorted",
                ));
            }
            pending.push(Reverse((next, index)));
        }
    }
    output.flush()
}

/// Combines a sorted, sharded local storage from each rank into shared buckets.
/// The returned storage is owned by rank zero.
pub(super) fn merge_kmer_storages(
    world: &World,
    workdir: TmpDir,
    local: Option<&KmerDiskStorage<RtSeq>>,
    k: u32,
    buckets: usize,
    threads: usize,
) -> io::Result<KmerDiskStorage<RtSeq>> {
    let mut root_k = k;
    let mut root_buckets = buckets;
    world.broadcast(&mut root_k, 0)?;
    world.broadcast(&mut root_buckets, 0)?;
    world.agree(if k != root_k || buckets != root_buckets || buckets == 0 {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "inconsistent MPI storage dimensions",
        ))
    } else {
        Ok(())
    })?;
    let width = RtSeq::get_data_size(k as usize);
    let owned_paths = world.agree(match local {
        None => Ok(Vec::new()),
        Some(storage) if storage.k() == k && storage.num_buckets() == buckets => {
            bucket_paths(storage)
        }
        Some(_) => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "inconsistent MPI bucket layout",
        )),
    })?;
    let mut partials = Vec::new();
    for rank in 0..world.world_size() {
        let mut paths = if rank == world.world_rank() {
            owned_paths.clone()
        } else {
            Vec::new()
        };
        world.broadcast(&mut paths, rank)?;
        if !paths.is_empty() {
            partials.push(paths);
        }
    }

    let mut merged = world.agree(if world.master() {
        KmerDiskStorage::new(workdir, k, KmerSegmentPolicy::new(buckets))
    } else {
        Ok(KmerDiskStorage::default())
    })?;
    let mut outputs = world.agree(if world.master() {
        (0..buckets)
            .map(|index| std::path::absolute(merged.create_at(index)?.path()))
            .collect::<io::Result<Vec<PathBuf>>>()
    } else {
        Ok(Vec::new())
    })?;
    world.broadcast(&mut outputs, 0)?;

    let assigned: Vec<_> = world.chunks_rr(outputs.len()).collect();
    let chunk_size = assigned.len().div_ceil(threads.max(1)).max(1);
    let result = thread::scope(|scope| {
        let jobs: Vec<_> = assigned
            .chunks(chunk_size)
            .map(|chunk| {
                let partials = &partials;
                let outputs = &outputs;
                scope.spawn(move || {
                    for &bucket in chunk {
                        merge_kmer_files(
                            partials.iter().map(|paths| &paths[bucket]),
                            &outputs[bucket],
                            width,
                        )?;
                    }
                    Ok::<_, io::Error>(())
                })
            })
            .collect();
        for job in jobs {
            job.join()
                .map_err(|_| io::Error::other("MPI bucket merge panicked"))??;
        }
        Ok(())
    });
    world.agree(result)?;
    Ok(merged)
}
