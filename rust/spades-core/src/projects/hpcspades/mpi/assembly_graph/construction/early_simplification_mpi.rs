// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::{
    common::{
        assembly_graph::construction::early_simplification::{
            EarlyLowComplexityClipperProcessor, EarlyTipClipperProcessor,
        },
        io::kmers::kmer_iterator::RawKmerIterator,
        kmer_index::{
            extension_index::kmer_extension_index::DeBruijnExtensionIndex, kmer_mph::boophf::Boophf,
        },
        sequence::rtseq::RtSeq,
    },
    projects::hpcspades::mpi::pipeline::partask_mpi::World,
};

fn clip_round(
    world: &World,
    index: &mut DeBruijnExtensionIndex<Boophf>,
    threads: usize,
    clip: impl FnOnce(
        &DeBruijnExtensionIndex<Boophf>,
        &mut [RawKmerIterator<RtSeq>],
        usize,
    ) -> io::Result<usize>,
) -> io::Result<usize> {
    let threads = threads.max(1);
    let mut chunks = world.agree(10_usize.checked_mul(threads).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "MPI clipping chunk count overflow",
        )
    }))?;
    world.broadcast(&mut chunks, 0)?;

    let local_count = world.agree(
        index
            .kmer_readers_partition(chunks, world.world_rank(), world.world_size())
            .and_then(|mut readers| clip(index, &mut readers, threads)),
    )?;
    let mut count = [local_count as u64];
    world.allreduce_sum(&mut count)?;
    let mut masks = index
        .raw_data()
        .iter()
        .map(|value| value.get_mask())
        .collect::<Vec<_>>();
    world.allreduce_and(&mut masks)?;
    index.and_raw(&masks);
    usize::try_from(count[0]).map_err(io::Error::other)
}

pub fn clip_tips_mpi(
    world: &World,
    index: &mut DeBruijnExtensionIndex<Boophf>,
    length_bound: usize,
    threads: usize,
) -> io::Result<usize> {
    clip_round(world, index, threads, |index, readers, threads| {
        EarlyTipClipperProcessor::new(index, length_bound).clip_tips_from_readers(readers, threads)
    })
}

pub fn remove_at_edges_and_tips_mpi(
    world: &World,
    index: &mut DeBruijnExtensionIndex<Boophf>,
    threads: usize,
) -> io::Result<(usize, usize)> {
    let edges = clip_round(world, index, threads, |index, readers, threads| {
        EarlyLowComplexityClipperProcessor::new(index, 0.8, 10, 200)
            .remove_at_edges_from_readers(readers, threads)
    })?;
    let tips = clip_round(world, index, threads, |index, readers, threads| {
        EarlyLowComplexityClipperProcessor::new(index, 0.8, 10, 200)
            .remove_at_tips_from_readers(readers, threads)
    })?;
    Ok((edges, tips))
}
