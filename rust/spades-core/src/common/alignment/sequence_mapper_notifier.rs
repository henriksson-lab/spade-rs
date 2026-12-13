// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::sync::Mutex;
use std::thread;

use crate::common::utils::logger::workflow::inherit;

use super::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;
use crate::common::io::reads::paired_read::{PairedRead, PairedReadSeq};
use crate::common::io::reads::read_stream_vector::ReadStreamList;
use crate::common::io::reads::single_read::{SingleRead, SingleReadSeq};
use crate::common::utils::perf::serial_time_trace::scope;

type ReadMapping = MappingPath<EdgeId>;
pub type Listeners<'a> = [&'a dyn SequenceMapperListener];

pub trait SequenceMapperListener: Sync {
    fn start_process_library(&self, _threads_count: usize) {}

    fn stop_process_library(&self) {}

    fn process_paired_read(
        &self,
        _thread_index: usize,
        _read: &PairedRead,
        _first: &ReadMapping,
        _second: &ReadMapping,
    ) {
    }

    fn process_paired_read_seq(
        &self,
        _thread_index: usize,
        _read: &PairedReadSeq,
        _first: &ReadMapping,
        _second: &ReadMapping,
    ) {
    }

    fn process_single_read(
        &self,
        _thread_index: usize,
        _read: &SingleRead,
        _mapping: &ReadMapping,
    ) {
    }

    fn process_single_read_seq(
        &self,
        _thread_index: usize,
        _read: &SingleReadSeq,
        _mapping: &ReadMapping,
    ) {
    }

    fn merge_buffer(&self, _thread_index: usize) {}

    fn serialize(&self, _stream: &mut dyn Write) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "listener cannot serialize",
        ))
    }

    fn deserialize(&self, _stream: &mut dyn Read) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "listener cannot deserialize",
        ))
    }

    fn merge_from_stream(&self, _stream: &mut dyn Read) -> io::Result<()> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "listener cannot merge a stream",
        ))
    }

    fn name(&self) -> &'static str {
        std::any::type_name::<Self>()
    }
}

pub trait MapperRead: Default {
    fn notify_process_read(
        &self,
        mapper: &dyn SequenceMapper,
        listeners: &Listeners<'_>,
        stream_index: usize,
    );
}

impl MapperRead for PairedReadSeq {
    fn notify_process_read(
        &self,
        mapper: &dyn SequenceMapper,
        listeners: &Listeners<'_>,
        stream_index: usize,
    ) {
        let path1 = mapper.map_sequence(&self.first().sequence(), false);
        let path2 = mapper.map_sequence(&self.second().sequence(), false);
        for &listener in listeners {
            listener.process_paired_read_seq(stream_index, self, &path1, &path2);
            listener.process_single_read_seq(stream_index, self.first(), &path1);
            listener.process_single_read_seq(stream_index, self.second(), &path2);
        }
    }
}

impl MapperRead for PairedRead {
    fn notify_process_read(
        &self,
        mapper: &dyn SequenceMapper,
        listeners: &Listeners<'_>,
        stream_index: usize,
    ) {
        let path1 = mapper.map_read(self.first(), false);
        let path2 = mapper.map_read(self.second(), false);
        for &listener in listeners {
            listener.process_paired_read(stream_index, self, &path1, &path2);
            listener.process_single_read(stream_index, self.first(), &path1);
            listener.process_single_read(stream_index, self.second(), &path2);
        }
    }
}

impl MapperRead for SingleReadSeq {
    fn notify_process_read(
        &self,
        mapper: &dyn SequenceMapper,
        listeners: &Listeners<'_>,
        stream_index: usize,
    ) {
        let path = mapper.map_sequence(&self.sequence(), false);
        for &listener in listeners {
            listener.process_single_read_seq(stream_index, self, &path);
        }
    }
}

impl MapperRead for SingleRead {
    fn notify_process_read(
        &self,
        mapper: &dyn SequenceMapper,
        listeners: &Listeners<'_>,
        stream_index: usize,
    ) {
        let path = mapper.map_read(self, false);
        for &listener in listeners {
            listener.process_single_read(stream_index, self, &path);
        }
    }
}

pub struct SequenceMapperNotifier<'a> {
    listeners: Vec<Vec<&'a dyn SequenceMapperListener>>,
}

impl<'a> SequenceMapperNotifier<'a> {
    const BUFFER_SIZE: usize = 200_000;

    pub fn new(lib_count: usize) -> Self {
        Self {
            listeners: vec![Vec::new(); lib_count],
        }
    }

    pub fn subscribe(
        &mut self,
        listener: &'a dyn SequenceMapperListener,
        lib_index: usize,
    ) -> io::Result<()> {
        let listeners = self
            .listeners
            .get_mut(lib_index)
            .ok_or_else(invalid_library)?;
        listeners.push(listener);
        Ok(())
    }

    pub(crate) fn listeners_at(&self, lib_index: usize) -> io::Result<&Listeners<'a>> {
        self.listeners
            .get(lib_index)
            .map(Vec::as_slice)
            .ok_or_else(invalid_library)
    }

    pub fn process_library<R: MapperRead>(
        &self,
        streams: &mut ReadStreamList<'_, R>,
        mapper: &dyn SequenceMapper,
        threads_count: usize,
    ) -> io::Result<()> {
        self.process_library_at(streams, 0, mapper, threads_count)
    }

    pub fn process_library_at<R: MapperRead>(
        &self,
        streams: &mut ReadStreamList<'_, R>,
        lib_index: usize,
        mapper: &dyn SequenceMapper,
        threads_count: usize,
    ) -> io::Result<()> {
        let library = lib_index.to_string();
        let _scope = scope("SequenceMapperNotifier::ProcessLibrary", &library);
        let listeners = self.listeners_at(lib_index)?;
        let stream_count = streams.size();
        let workers = if threads_count == 0 {
            stream_count
        } else {
            threads_count.min(stream_count)
        };
        streams.reset()?;
        self.notify_start_process_library(lib_index, stream_count);

        let mapped = if workers == 0 {
            Ok(())
        } else {
            let merge_lock = Mutex::new(());
            let mut inputs: Vec<_> = streams.iter_mut().enumerate().collect();
            thread::scope(|scope| {
                let mut tasks = Vec::with_capacity(workers);
                let mut remaining = inputs.as_mut_slice();
                for worker in 0..workers {
                    let length =
                        stream_count / workers + usize::from(worker < stream_count % workers);
                    let (chunk, tail) = remaining.split_at_mut(length);
                    remaining = tail;
                    let merge_lock = &merge_lock;
                    tasks.push(thread::Builder::new().spawn_scoped(
                        scope,
                        inherit(move || {
                            for (stream_index, stream) in chunk {
                                let mut size = 0;
                                let mut read = R::default();
                                while !stream.eof() {
                                    if size == Self::BUFFER_SIZE {
                                        let _guard =
                                            merge_lock.lock().expect("mapper merge lock poisoned");
                                        self.notify_merge_buffer(lib_index, *stream_index);
                                        size = 0;
                                    }
                                    stream.read(&mut read)?;
                                    size += 1;
                                    read.notify_process_read(mapper, listeners, *stream_index);
                                }
                            }
                            Ok::<_, io::Error>(())
                        }),
                    )?);
                }
                let mut result = Ok(());
                for task in tasks {
                    let task_result = task
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
                    result = result.and(task_result);
                }
                result
            })
        };

        if mapped.is_ok() {
            for i in 0..stream_count {
                self.notify_merge_buffer(lib_index, i);
            }
        }
        let closed = streams.close();
        self.notify_stop_process_library(lib_index);
        mapped.and(closed)
    }

    fn notify_start_process_library(&self, lib_index: usize, thread_count: usize) {
        for &listener in &self.listeners[lib_index] {
            listener.start_process_library(thread_count);
        }
    }

    fn notify_stop_process_library(&self, lib_index: usize) {
        for &listener in &self.listeners[lib_index] {
            listener.stop_process_library();
        }
    }

    fn notify_merge_buffer(&self, lib_index: usize, stream_index: usize) {
        let stream = stream_index.to_string();
        let _scope = scope("SequenceMapperNotifier::MergeBuffer", &stream);
        for &listener in &self.listeners[lib_index] {
            listener.merge_buffer(stream_index);
        }
    }
}

impl Default for SequenceMapperNotifier<'_> {
    fn default() -> Self {
        Self::new(1)
    }
}

pub trait MapLibBase {
    fn agree_on_preparation(&self, result: io::Result<()>) -> io::Result<()> {
        result
    }

    fn map_paired(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, PairedRead>,
    ) -> io::Result<()>;

    fn map_single(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, SingleRead>,
    ) -> io::Result<()>;

    fn map_single_seq(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, SingleReadSeq>,
    ) -> io::Result<()>;

    fn map_paired_seq(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, PairedReadSeq>,
    ) -> io::Result<()>;
}

pub fn prepare_mapping<T>(map_lib: &dyn MapLibBase, result: io::Result<T>) -> io::Result<T> {
    let mut prepared = None;
    map_lib.agree_on_preparation(result.map(|value| prepared = Some(value)))?;
    prepared.ok_or_else(|| io::Error::other("mapping preparation failed"))
}

pub struct MapLibFunc;

impl MapLibFunc {
    fn map_lib<R: MapperRead>(
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, R>,
    ) -> io::Result<()> {
        let mut notifier = SequenceMapperNotifier::default();
        for &listener in listeners {
            notifier.subscribe(listener, 0)?;
        }
        notifier.process_library(streams, mapper, 0)
    }
}

impl MapLibBase for MapLibFunc {
    fn map_paired(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, PairedRead>,
    ) -> io::Result<()> {
        Self::map_lib(listeners, mapper, streams)
    }

    fn map_single(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, SingleRead>,
    ) -> io::Result<()> {
        Self::map_lib(listeners, mapper, streams)
    }

    fn map_single_seq(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, SingleReadSeq>,
    ) -> io::Result<()> {
        Self::map_lib(listeners, mapper, streams)
    }

    fn map_paired_seq(
        &self,
        listeners: &Listeners<'_>,
        mapper: &dyn SequenceMapper,
        streams: &mut ReadStreamList<'_, PairedReadSeq>,
    ) -> io::Result<()> {
        Self::map_lib(listeners, mapper, streams)
    }
}

fn invalid_library() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, "invalid mapping library index")
}
