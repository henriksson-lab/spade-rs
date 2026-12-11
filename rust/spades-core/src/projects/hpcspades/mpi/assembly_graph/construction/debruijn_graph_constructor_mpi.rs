// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{cmp::Ordering, io, thread};

use crate::{
    common::{
        assembly_graph::{
            construction::debruijn_graph_constructor::{
                FastGraphFromSequencesConstructor, UnbranchingPathExtractor,
            },
            core::graph::Graph,
        },
        io::binary::{Serializer, graph::GraphIo},
        kmer_index::{
            extension_index::kmer_extension_index::DeBruijnExtensionIndex, kmer_mph::boophf::Boophf,
        },
        sequence::sequence::Sequence,
    },
    projects::hpcspades::mpi::pipeline::{
        broadcast_stream::{transfer, transfer_with},
        partask_mpi::World,
    },
};

/// Condenses the distributed extension index and publishes graph topology to every rank.
pub fn construct_graph_mpi(
    world: &World,
    graph: &mut Graph,
    index: &DeBruijnExtensionIndex<Boophf>,
    keep_perfect_loops: bool,
    threads: usize,
) -> io::Result<()> {
    let k = graph.k() as usize;
    let threads = threads.max(1);
    let mut chunks = world.agree(16_usize.checked_mul(threads).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "MPI path chunk count overflow")
    }))?;
    world.broadcast(&mut chunks, 0)?;
    world.agree(if index.k() == k {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "MPI graph and extension index k differ",
        ))
    })?;

    let mut local_readers = world.agree(index.kmer_readers_partition(
        chunks,
        world.world_rank(),
        world.world_size(),
    ))?;
    let extractor = UnbranchingPathExtractor::new(index, k);
    let readers_per_thread = local_readers.len().div_ceil(threads).max(1);
    let paths = thread::scope(|scope| {
        let jobs: Vec<_> = local_readers
            .chunks_mut(readers_per_thread)
            .map(|readers| {
                let extractor = &extractor;
                scope.spawn(move || extractor.extract_unbranching_paths_from_readers(readers))
            })
            .collect();
        let mut paths = Vec::new();
        for job in jobs {
            paths.extend(
                job.join()
                    .map_err(|_| io::Error::other("MPI path extractor panicked"))??,
            );
        }
        Ok(paths)
    });
    let mut local_paths = world.agree(paths)?;
    let mut sequences = if world.master() {
        std::mem::take(&mut local_paths)
    } else {
        Vec::new()
    };

    for node in 1..world.world_size() {
        transfer(
            world,
            node,
            |output| {
                local_paths.len().write(output)?;
                for path in &local_paths {
                    if !path.bin_write(output) {
                        return Err(io::Error::other("failed to write MPI sequence"));
                    }
                }
                Ok(())
            },
            |input| {
                if world.master() {
                    let count = usize::read(input)?;
                    sequences.try_reserve(count).map_err(io::Error::other)?;
                    for _ in 0..count {
                        let mut sequence = Sequence::default();
                        if !sequence.bin_read(input) {
                            return Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                "incomplete MPI sequence",
                            ));
                        }
                        sequences.push(sequence);
                    }
                }
                Ok(())
            },
        )?;
    }

    world.agree(if world.master() {
        index.remove_sequences(&sequences);
        let finish = if keep_perfect_loops {
            extractor
                .collect_loops(chunks)
                .map(|loops| sequences.extend(loops))
        } else {
            Ok(())
        };
        finish.map(|()| {
            sequences.sort_unstable_by(|lhs, rhs| {
                if Sequence::raw_compare(lhs, rhs) {
                    Ordering::Less
                } else if Sequence::raw_compare(rhs, lhs) {
                    Ordering::Greater
                } else {
                    Ordering::Equal
                }
            });
            FastGraphFromSequencesConstructor::new(k, index).construct_graph(graph, &sequences);
        })
    } else {
        Ok(())
    })?;

    transfer_with(
        world,
        0,
        graph,
        |graph, output| GraphIo::default().bin_write(output, graph),
        |graph, input| GraphIo::default().bin_read(input, graph).map(|_| ()),
    )
}
