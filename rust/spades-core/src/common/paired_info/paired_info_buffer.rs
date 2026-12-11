// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::io::{self, Read, Write};

use crate::common::assembly_graph::core::graph_core::{DataMaster, EdgeId, GraphCore};
use crate::common::io::binary::Serializer;

use super::histogram::Histogram;
use super::histptr::{StrongWeakPtr, make_sw};
use super::index_point::{DeDistance, IndexPointTraits};

pub type EdgePair = (EdgeId, EdgeId);
pub type InnerHistPtr<P> = StrongWeakPtr<Histogram<P>, EdgePair>;
pub type InnerMap<P> = BTreeMap<EdgeId, InnerHistPtr<P>>;
pub type StorageMap<P> = BTreeMap<EdgeId, InnerMap<P>>;

pub fn conjugate_pair<M: DataMaster>(graph: &GraphCore<M>, pair: EdgePair) -> EdgePair {
    (graph.conjugate_edge(pair.1), graph.conjugate_edge(pair.0))
}

pub fn is_canonical<M: DataMaster>(graph: &GraphCore<M>, pair: EdgePair) -> bool {
    pair <= conjugate_pair(graph, pair)
}

pub fn min_max_conjugate_pair<M: DataMaster>(
    graph: &GraphCore<M>,
    pair: EdgePair,
) -> (EdgePair, EdgePair) {
    let conjugate = conjugate_pair(graph, pair);
    (pair.min(conjugate), pair.max(conjugate))
}

pub fn is_self_conj<M: DataMaster>(graph: &GraphCore<M>, pair: EdgePair) -> bool {
    pair.0 == graph.conjugate_edge(pair.1)
}

pub fn calc_offset<M: DataMaster>(graph: &GraphCore<M>, edge: EdgeId) -> DeDistance {
    graph.edge_length(edge).into()
}

pub struct PairedBuffer<T: IndexPointTraits> {
    pub(super) storage: StorageMap<T::Gapped>,
    pub(super) size: usize,
}

impl<T: IndexPointTraits> PairedBuffer<T> {
    pub fn new() -> Self {
        Self {
            storage: BTreeMap::new(),
            size: 0,
        }
    }

    pub fn size(&self) -> usize {
        self.size
    }

    pub fn clear(&mut self) {
        self.storage.clear();
        self.size = 0;
    }

    pub fn lock_table(&mut self) -> &mut StorageMap<T::Gapped> {
        &mut self.storage
    }

    pub fn add<M: DataMaster>(
        &mut self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
        point: T::Expanded,
    ) {
        let point = T::shrink(point, calc_offset(graph, e1));
        let (first, last) = min_max_conjugate_pair(graph, (e1, e2));
        self.insert_canonical(first, last, point);
    }

    pub fn add_many<M: DataMaster>(
        &mut self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
        hist: impl IntoIterator<Item = T::Expanded>,
    ) {
        let offset = calc_offset(graph, e1);
        let mut points = hist.into_iter().peekable();
        if points.peek().is_some() {
            let (first, last) = min_max_conjugate_pair(graph, (e1, e2));
            self.insert_many_canonical(first, last, offset, points);
        }
    }

    pub(super) fn insert_many_canonical(
        &mut self,
        first: EdgePair,
        last: EdgePair,
        offset: DeDistance,
        points: impl IntoIterator<Item = T::Expanded>,
    ) {
        for point in points {
            self.insert_canonical(first, last, T::shrink(point, offset));
        }
    }

    pub(super) fn insert_canonical(&mut self, first: EdgePair, last: EdgePair, point: T::Gapped) {
        let owner = self.ensure_owner(first, last);
        let hist = self.owned_hist_mut(owner).expect("paired histogram owner");
        let added = hist.merge_point(point);
        if first == last {
            // The upstream self-conjugate pair receives both observations.
            hist.merge_point(point);
            self.size += added;
        } else {
            self.size += 2 * added;
        }
    }

    pub(super) fn merge<M: DataMaster>(
        &mut self,
        graph: &GraphCore<M>,
        pair: EdgePair,
        incoming: &Histogram<T::Gapped>,
    ) {
        let (first, last) = min_max_conjugate_pair(graph, pair);
        let owner = self.ensure_owner(first, last);
        let hist = self.owned_hist_mut(owner).expect("paired histogram owner");
        let added = hist.merge(incoming.iter().copied());
        if first == last {
            hist.merge(incoming.iter().copied());
            self.size = self.size.wrapping_add(added);
        } else {
            self.size = self.size.wrapping_add(added.wrapping_mul(2));
        }
    }

    fn ensure_owner(&mut self, first: EdgePair, last: EdgePair) -> EdgePair {
        if let Some(owner) = self.owner(first) {
            return owner;
        }
        self.storage
            .entry(first.0)
            .or_default()
            .insert(first.1, make_sw(Histogram::new()));
        if first != last {
            self.insert_hist_view(last, first);
        }
        first
    }

    fn insert_hist_view(&mut self, view: EdgePair, owner: EdgePair) {
        let previous = self
            .storage
            .entry(view.0)
            .or_default()
            .insert(view.1, StrongWeakPtr::Weak(owner));
        assert!(
            previous.is_none(),
            "paired histogram insertion inconsistency"
        );
    }

    pub(super) fn owner(&self, pair: EdgePair) -> Option<EdgePair> {
        match self.storage.get(&pair.0)?.get(&pair.1)? {
            StrongWeakPtr::Strong(_) => Some(pair),
            StrongWeakPtr::Weak(owner) => Some(*owner),
        }
    }

    pub(super) fn owned_hist_mut(&mut self, owner: EdgePair) -> Option<&mut Histogram<T::Gapped>> {
        self.storage
            .get_mut(&owner.0)?
            .get_mut(&owner.1)?
            .as_owned_mut()
    }

    pub(super) fn hist(&self, pair: EdgePair) -> Option<&Histogram<T::Gapped>> {
        let owner = self.owner(pair)?;
        self.storage.get(&owner.0)?.get(&owner.1)?.as_owned()
    }

    pub(super) fn remove_entry(&mut self, pair: EdgePair) {
        if let Some(row) = self.storage.get_mut(&pair.0) {
            row.remove(&pair.1);
            if row.is_empty() {
                self.storage.remove(&pair.0);
            }
        }
    }

    pub fn bin_write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.storage.len().write(stream)?;
        for (&e1, row) in &self.storage {
            e1.write(stream)?;
            for (&e2, entry) in row {
                if let Some(histogram) = entry.as_owned() {
                    e2.write(stream)?;
                    histogram.write(stream)?;
                }
            }
            EdgeId::NONE.write(stream)?;
        }
        Ok(())
    }

    pub fn bin_read<M: DataMaster, R: Read + ?Sized>(
        &mut self,
        graph: &GraphCore<M>,
        stream: &mut R,
    ) -> io::Result<()> {
        let mut loaded = Self::new();
        let storage_size = usize::read(stream)?;
        for _ in 0..storage_size {
            let e1 = EdgeId::read(stream)?;
            if !graph.contains_edge(e1) {
                return Err(invalid_index("paired index refers to a missing first edge"));
            }
            loop {
                let e2 = EdgeId::read(stream)?;
                if e2 == EdgeId::NONE {
                    break;
                }
                if !graph.contains_edge(e2) {
                    return Err(invalid_index(
                        "paired index refers to a missing second edge",
                    ));
                }
                let pair = (e1, e2);
                let conjugate = conjugate_pair(graph, pair);
                if loaded.owner(pair).is_some() || loaded.owner(conjugate).is_some() {
                    return Err(invalid_index("duplicate paired index histogram"));
                }
                let histogram = Histogram::<T::Gapped>::read(stream)?;
                loaded.size += histogram.size() * if pair == conjugate { 1 } else { 2 };
                loaded
                    .storage
                    .entry(e1)
                    .or_default()
                    .insert(e2, make_sw(histogram));
                if pair != conjugate {
                    loaded.insert_hist_view(conjugate, pair);
                }
            }
        }
        *self = loaded;
        Ok(())
    }
}

impl<T: IndexPointTraits> Default for PairedBuffer<T> {
    fn default() -> Self {
        Self::new()
    }
}

pub(super) fn invalid_index(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}
