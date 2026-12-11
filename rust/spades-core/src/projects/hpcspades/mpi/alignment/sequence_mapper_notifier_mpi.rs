// Copyright (c) 2015-2021 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};

use crate::common::{
    alignment::{
        sequence_mapper_fwd::SequenceMapper,
        sequence_mapper_notifier::{
            Listeners, MapLibBase, MapperRead, SequenceMapperListener, SequenceMapperNotifier,
        },
    },
    io::{
        binary::{bin_read, bin_write},
        reads::{
            paired_read::{PairedRead, PairedReadSeq},
            read_stream_vector::ReadStreamList,
            single_read::{SingleRead, SingleReadSeq},
        },
    },
};

use super::super::pipeline::{
    broadcast_stream::{self, Peer},
    partask_mpi::World,
};

const LISTENER_MARKER: usize = 0xDEADBEEF;

pub struct SequenceMapperNotifierMpi<'a, 'b> {
    world: &'a World,
    notifier: SequenceMapperNotifier<'b>,
}

impl<'a, 'b> SequenceMapperNotifierMpi<'a, 'b> {
    pub fn new(world: &'a World, lib_count: usize) -> Self {
        Self {
            world,
            notifier: SequenceMapperNotifier::new(lib_count),
        }
    }

    pub fn subscribe(
        &mut self,
        listener: &'b dyn SequenceMapperListener,
        lib_index: usize,
    ) -> io::Result<()> {
        self.notifier.subscribe(listener, lib_index)
    }

    fn pyramid_merge_mpi(&self, listener: &dyn SequenceMapperListener) -> io::Result<()> {
        let _scope = self
            .world
            .time_trace_scope("merge listener", listener.name());
        let size = self.world.world_size();
        let rank = self.world.world_rank();
        let mut step = 1;
        while step < size {
            let position = rank % (2 * step);
            let peer = if position == 0 && rank + step < size {
                Peer::ReceiveFrom(rank + step)
            } else if position == step {
                Peer::SendTo(rank - step)
            } else {
                Peer::Idle
            };
            broadcast_stream::exchange(
                self.world,
                peer,
                |output| write_listener(output, listener),
                |input| {
                    read_listener(input, listener, |listener, input| {
                        listener.merge_from_stream(input)
                    })
                },
            )?;
            step *= 2;
        }
        Ok(())
    }

    fn sync_listeners(&self, listeners: &Listeners<'_>) -> io::Result<()> {
        let role = if self.world.master() {
            "master"
        } else {
            "worker"
        };
        let _scope = self.world.time_trace_scope("sync listeners", role);
        broadcast_stream::transfer(
            self.world,
            0,
            |output| {
                for &listener in listeners {
                    write_listener(output, listener)?;
                }
                Ok(())
            },
            |input| {
                for &listener in listeners {
                    read_listener(input, listener, |listener, input| {
                        listener.deserialize(input)
                    })?;
                }
                Ok(())
            },
        )
    }

    pub fn process_library<R: MapperRead>(
        &self,
        streams: &mut ReadStreamList<'_, R>,
        mapper: &dyn SequenceMapper,
        threads: usize,
    ) -> io::Result<()> {
        self.process_library_at(streams, 0, mapper, threads)
    }

    pub fn process_library_at<R: MapperRead>(
        &self,
        streams: &mut ReadStreamList<'_, R>,
        lib_index: usize,
        mapper: &dyn SequenceMapper,
        threads: usize,
    ) -> io::Result<()> {
        if self.world.world_size() == 1 {
            return self
                .notifier
                .process_library_at(streams, lib_index, mapper, threads);
        }
        let listeners = self.world.agree(self.notifier.listeners_at(lib_index))?;
        let shape = (streams.size(), listeners.len());
        let mut expected = shape;
        self.world.broadcast(&mut expected, 0)?;
        self.world.agree(if shape == expected {
            Ok(())
        } else {
            Err(io::Error::other(
                "MPI read stream or listener count differs across ranks",
            ))
        })?;
        self.world.execute_on_subset(streams, |local_streams| {
            self.notifier
                .process_library_at(local_streams, lib_index, mapper, threads)
        })?;
        if listeners.is_empty() {
            return Ok(());
        }
        for &listener in listeners {
            self.pyramid_merge_mpi(listener)?;
        }
        self.sync_listeners(listeners)
    }
}

fn write_listener(stream: &mut dyn Write, listener: &dyn SequenceMapperListener) -> io::Result<()> {
    bin_write(stream, &LISTENER_MARKER)?;
    listener.serialize(stream)?;
    bin_write(stream, &LISTENER_MARKER)
}

fn read_listener(
    stream: &mut dyn Read,
    listener: &dyn SequenceMapperListener,
    decode: impl FnOnce(&dyn SequenceMapperListener, &mut dyn Read) -> io::Result<()>,
) -> io::Result<()> {
    let read_marker = |stream: &mut dyn Read| {
        if bin_read::<usize, _>(stream)? == LISTENER_MARKER {
            Ok(())
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid MPI stream marker for {}", listener.name()),
            ))
        }
    };
    read_marker(stream)?;
    decode(listener, stream)?;
    read_marker(stream)
}

pub struct MapLibFuncMpi<'a> {
    world: &'a World,
    threads: usize,
}

impl<'a> MapLibFuncMpi<'a> {
    pub fn new(world: &'a World) -> Self {
        Self { world, threads: 0 }
    }

    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    fn map_lib<R: MapperRead>(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, R>,
    ) -> io::Result<()> {
        let mut notifier = SequenceMapperNotifierMpi::new(self.world, 1);
        for &listener in listeners {
            notifier.subscribe(listener, 0)?;
        }
        notifier.process_library(streams, mapper, self.threads)
    }
}

impl MapLibBase for MapLibFuncMpi<'_> {
    fn agree_on_preparation(&self, result: io::Result<()>) -> io::Result<()> {
        self.world.agree(result)
    }

    fn map_paired(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, PairedRead>,
    ) -> io::Result<()> {
        self.map_lib(listeners, mapper, streams)
    }

    fn map_single(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, SingleRead>,
    ) -> io::Result<()> {
        self.map_lib(listeners, mapper, streams)
    }

    fn map_single_seq(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, SingleReadSeq>,
    ) -> io::Result<()> {
        self.map_lib(listeners, mapper, streams)
    }

    fn map_paired_seq(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, PairedReadSeq>,
    ) -> io::Result<()> {
        self.map_lib(listeners, mapper, streams)
    }
}
