// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::io::{self, Read, Write};
use std::sync::{Mutex, MutexGuard};

use xxhash_rust::xxh3::xxh3_64;

use crate::common::assembly_graph::core::graph_core::{DataMaster, EdgeId, GraphCore};
use crate::common::io::binary::Serializer;

use super::histptr::StrongWeakPtr;
use super::index_point::{IndexPointTraits, PointTraits, RawPointTraits};
use super::paired_info_buffer::{PairedBuffer, calc_offset, min_max_conjugate_pair};

const SHARDS: usize = 64;

pub struct EdgeIdHasher;

impl EdgeIdHasher {
    pub fn hash(edge: EdgeId) -> u64 {
        xxh3_64(&edge.int_id().to_ne_bytes())
    }
}

/// A pair and its conjugate share a shard so a histogram and its view are
/// published together. Unrelated canonical first edges can update in parallel.
pub struct ConcurrentPairedBuffer<T: IndexPointTraits> {
    shards: [Mutex<PairedBuffer<T>>; SHARDS],
}

impl<T: IndexPointTraits> ConcurrentPairedBuffer<T> {
    pub fn new() -> Self {
        Self {
            shards: std::array::from_fn(|_| Mutex::new(PairedBuffer::new())),
        }
    }

    fn shard(edge: EdgeId) -> usize {
        EdgeIdHasher::hash(edge) as usize % SHARDS
    }

    pub fn size(&self) -> usize {
        self.lock_table().iter().map(|shard| shard.size()).sum()
    }

    pub fn clear(&self) {
        for shard in &mut self.lock_table() {
            shard.clear();
        }
    }

    pub fn lock_table(&self) -> [MutexGuard<'_, PairedBuffer<T>>; SHARDS] {
        std::array::from_fn(|index| self.shards[index].lock().expect("paired buffer shard"))
    }

    pub fn add<M: DataMaster>(
        &self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
        point: T::Expanded,
    ) {
        let (first, last) = min_max_conjugate_pair(graph, (e1, e2));
        self.shards[Self::shard(first.0)]
            .lock()
            .expect("paired buffer shard")
            .insert_canonical(first, last, T::shrink(point, calc_offset(graph, e1)));
    }

    pub fn add_many<M: DataMaster>(
        &self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
        hist: impl IntoIterator<Item = T::Expanded>,
    ) {
        let (first, last) = min_max_conjugate_pair(graph, (e1, e2));
        self.shards[Self::shard(first.0)]
            .lock()
            .expect("paired buffer shard")
            .insert_many_canonical(first, last, calc_offset(graph, e1), hist);
    }

    pub fn take(&self) -> PairedBuffer<T> {
        let mut result = PairedBuffer::new();
        for shard in &mut self.lock_table() {
            let removed = std::mem::take(&mut **shard);
            result.size += removed.size;
            for (edge, mut row) in removed.storage {
                result.storage.entry(edge).or_default().append(&mut row);
            }
        }
        result
    }

    pub fn bin_write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        let shards = self.lock_table();
        let mut rows = BTreeMap::<_, BTreeMap<_, _>>::new();
        for shard in &shards {
            for (&e1, row) in &shard.storage {
                let output = rows.entry(e1).or_default();
                for (&e2, entry) in row {
                    if let Some(hist) = entry.as_owned() {
                        output.insert(e2, hist);
                    }
                }
            }
        }
        rows.len().write(stream)?;
        for (e1, row) in rows {
            e1.write(stream)?;
            for (e2, histogram) in row {
                e2.write(stream)?;
                histogram.write(stream)?;
            }
            EdgeId::NONE.write(stream)?;
        }
        Ok(())
    }

    pub fn bin_read<M: DataMaster, R: Read + ?Sized>(
        &self,
        graph: &GraphCore<M>,
        stream: &mut R,
    ) -> io::Result<()> {
        let mut buffer = PairedBuffer::<T>::new();
        buffer.bin_read(graph, stream)?;
        let mut shards = self.lock_table();
        for shard in &mut shards {
            shard.clear();
        }
        for (e1, row) in buffer.storage {
            for (e2, entry) in row {
                let pair = (e1, e2);
                let (first, last) = min_max_conjugate_pair(graph, pair);
                let shard = &mut shards[Self::shard(first.0)];
                if let StrongWeakPtr::Strong(hist) = &entry {
                    shard.size += hist.size() * if first == last { 1 } else { 2 };
                }
                shard.storage.entry(e1).or_default().insert(e2, entry);
            }
        }
        Ok(())
    }
}

impl<T: IndexPointTraits> Default for ConcurrentPairedBuffer<T> {
    fn default() -> Self {
        Self::new()
    }
}

pub type ConcurrentPairedInfoBuffer = ConcurrentPairedBuffer<RawPointTraits>;
pub type ConcurrentClusteredPairedInfoBuffer = ConcurrentPairedBuffer<PointTraits>;
