// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, thread};

use crate::common::{
    assembly_graph::core::graph::EdgeId,
    paired_info::{
        distance_estimation::{Buffer, DistanceGraph},
        paired_info::PairedInfoIndex,
    },
};

use super::super::pipeline::{broadcast_stream::transfer, partask_mpi::World};

pub struct DistanceEstimatorMpi<'a> {
    world: &'a World,
    graph: &'a DistanceGraph,
}

impl<'a> DistanceEstimatorMpi<'a> {
    pub fn new(world: &'a World, graph: &'a DistanceGraph) -> Self {
        Self { world, graph }
    }

    pub fn estimate(
        &self,
        result: &mut PairedInfoIndex,
        threads: usize,
        process_edge: impl Fn(EdgeId, &Buffer) + Sync,
    ) -> io::Result<()> {
        let edges: Vec<_> = self
            .graph
            .edges()
            .skip(self.world.world_rank())
            .step_by(self.world.world_size())
            .collect();
        let buffer = Buffer::new();
        let chunk_size = edges.len().div_ceil(threads.max(1)).max(1);
        let prepared = thread::scope(|scope| {
            let jobs: Vec<_> = edges
                .chunks(chunk_size)
                .map(|chunk| {
                    let buffer = &buffer;
                    let process_edge = &process_edge;
                    scope.spawn(move || {
                        for &edge in chunk {
                            process_edge(edge, buffer);
                        }
                    })
                })
                .collect();
            for job in jobs {
                job.join()
                    .map_err(|_| io::Error::other("MPI distance estimator worker panicked"))?;
            }
            Ok(())
        });
        self.world.agree(prepared)?;

        if self.world.master() {
            result.merge(self.graph, &buffer.take());
        }
        for rank in 1..self.world.world_size() {
            transfer(
                self.world,
                rank,
                |output| buffer.bin_write(output),
                |input| {
                    if self.world.master() {
                        let incoming = Buffer::new();
                        incoming.bin_read(self.graph, input)?;
                        result.merge(self.graph, &incoming.take());
                    }
                    Ok(())
                },
            )?;
        }

        let mut received = PairedInfoIndex::new();
        transfer(
            self.world,
            0,
            |output| result.bin_write(output),
            |input| received.bin_read(self.graph, input),
        )?;
        if self.world.worker() {
            *result = received;
        }
        Ok(())
    }
}
