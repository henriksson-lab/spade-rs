// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet, btree_map};
use std::io::{self, Read, Write};
use std::ops::{Deref, DerefMut, Index, IndexMut};
use std::slice;
use std::sync::{Arc, RwLock, Weak};

use crate::common::assembly_graph::core::action_handlers::{ActionHandler, GraphActionHandler};
use crate::common::assembly_graph::core::graph_core::{DataMaster, EdgeId, GraphCore};
use crate::common::assembly_graph::core::observable_graph::{HandlerId, ObservableGraph};
use crate::common::io::binary::Serializer;

use super::histogram::Histogram;
use super::index_point::{DeDistance, IndexPoint, IndexPointTraits, PointTraits, RawPointTraits};
use super::paired_info_buffer::{
    InnerHistPtr, InnerMap, PairedBuffer, StorageMap, calc_offset, conjugate_pair, invalid_index,
    is_canonical,
};

pub struct HistProxy<'a, T: IndexPointTraits> {
    points: &'a [T::Gapped],
    offset: DeDistance,
    back: bool,
}

impl<'a, T: IndexPointTraits> HistProxy<'a, T> {
    pub fn new(hist: &'a Histogram<T::Gapped>, offset: DeDistance, back: bool) -> Self {
        Self {
            points: hist.as_slice(),
            offset,
            back,
        }
    }

    pub fn empty_hist() -> Self {
        Self {
            points: &[],
            offset: DeDistance::default(),
            back: false,
        }
    }

    pub fn iter(&self) -> HistIterator<'a, T> {
        HistIterator {
            iter: self.points.iter(),
            offset: self.offset,
            back: self.back,
        }
    }

    pub fn min(&self) -> Option<T::Expanded> {
        self.iter().next()
    }

    pub fn max(&self) -> Option<T::Expanded> {
        self.iter().next_back()
    }

    pub fn unwrap(&self) -> Histogram<T::Expanded> {
        self.iter().collect()
    }

    pub fn size(&self) -> usize {
        self.points.len()
    }

    pub fn empty(&self) -> bool {
        self.points.is_empty()
    }
}

impl<'a, T: IndexPointTraits> IntoIterator for HistProxy<'a, T> {
    type Item = T::Expanded;
    type IntoIter = HistIterator<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub struct HistIterator<'a, T: IndexPointTraits> {
    iter: slice::Iter<'a, T::Gapped>,
    offset: DeDistance,
    back: bool,
}

impl<T: IndexPointTraits> HistIterator<'_, T> {
    fn expand(&self, point: T::Gapped) -> T::Expanded {
        let point = T::expand(point, self.offset);
        if self.back {
            point.with_distance(-point.distance())
        } else {
            point
        }
    }
}

impl<T: IndexPointTraits> Iterator for HistIterator<'_, T> {
    type Item = T::Expanded;

    fn next(&mut self) -> Option<Self::Item> {
        let point = if self.back {
            self.iter.next_back()
        } else {
            self.iter.next()
        }?;
        Some(self.expand(*point))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.iter.size_hint()
    }
}

impl<T: IndexPointTraits> DoubleEndedIterator for HistIterator<'_, T> {
    fn next_back(&mut self) -> Option<Self::Item> {
        let point = if self.back {
            self.iter.next()
        } else {
            self.iter.next_back()
        }?;
        Some(self.expand(*point))
    }
}

impl<T: IndexPointTraits> ExactSizeIterator for HistIterator<'_, T> {}

pub type EdgeHist<'a, T> = (EdgeId, HistProxy<'a, T>);

pub struct EdgeProxy<'a, T: IndexPointTraits, M: DataMaster> {
    graph: &'a GraphCore<M>,
    index: &'a PairedIndex<T>,
    row: Option<&'a InnerMap<T::Gapped>>,
    edge: EdgeId,
    half: bool,
}

impl<'a, T: IndexPointTraits, M: DataMaster> EdgeProxy<'a, T, M> {
    fn new(graph: &'a GraphCore<M>, index: &'a PairedIndex<T>, edge: EdgeId, half: bool) -> Self {
        let row = index.storage.get(&edge);
        Self {
            graph,
            index,
            row,
            edge,
            half,
        }
    }

    pub fn iter(&self) -> EdgeIterator<'a, T, M> {
        EdgeIterator {
            graph: self.graph,
            index: self.index,
            keys: self.row.map(BTreeMap::keys),
            edge: self.edge,
            half: self.half,
        }
    }

    pub fn get(&self, e2: EdgeId) -> HistProxy<'a, T> {
        if self.half && !is_canonical(self.graph, (self.edge, e2)) {
            return HistProxy::empty_hist();
        }
        self.index.get(self.graph, self.edge, e2)
    }

    pub fn empty(&self) -> bool {
        self.row.is_none_or(BTreeMap::is_empty)
    }
}

impl<'a, T: IndexPointTraits, M: DataMaster> IntoIterator for EdgeProxy<'a, T, M> {
    type Item = EdgeHist<'a, T>;
    type IntoIter = EdgeIterator<'a, T, M>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub struct EdgeIterator<'a, T: IndexPointTraits, M: DataMaster> {
    graph: &'a GraphCore<M>,
    index: &'a PairedIndex<T>,
    keys: Option<btree_map::Keys<'a, EdgeId, InnerHistPtr<T::Gapped>>>,
    edge: EdgeId,
    half: bool,
}

impl<'a, T: IndexPointTraits, M: DataMaster> Iterator for EdgeIterator<'a, T, M> {
    type Item = EdgeHist<'a, T>;

    fn next(&mut self) -> Option<Self::Item> {
        let keys = self.keys.as_mut()?;
        let e2 = *keys.find(|&&e2| !self.half || is_canonical(self.graph, (self.edge, e2)))?;
        Some((e2, self.index.get(self.graph, self.edge, e2)))
    }
}

pub struct PairedIndex<T: IndexPointTraits> {
    buffer: PairedBuffer<T>,
}

impl<T: IndexPointTraits> PairedIndex<T> {
    pub fn new() -> Self {
        Self {
            buffer: PairedBuffer::new(),
        }
    }

    pub fn data(&self) -> &StorageMap<T::Gapped> {
        &self.storage
    }

    pub fn merge<M: DataMaster>(&mut self, graph: &GraphCore<M>, incoming: &PairedBuffer<T>) {
        if incoming.size() == 0 {
            return;
        }
        for (&e1, row) in &incoming.storage {
            for &e2 in row.keys() {
                let pair = (e1, e2);
                if is_canonical(graph, pair) {
                    self.buffer.merge(
                        graph,
                        pair,
                        incoming.hist(pair).expect("paired histogram owner"),
                    );
                }
            }
        }
        assert!(
            self.size() >= incoming.size(),
            "paired index merge lost entries"
        );
    }

    pub fn merge_assign<M: DataMaster>(
        &mut self,
        graph: &GraphCore<M>,
        incoming: &mut PairedBuffer<T>,
    ) {
        self.merge(graph, incoming);
        incoming.clear();
    }

    pub fn move_assign(&mut self, incoming: &mut PairedBuffer<T>) {
        self.buffer = std::mem::take(incoming);
    }

    pub fn remove_point<M: DataMaster>(
        &mut self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
        point: T::Expanded,
    ) -> usize {
        let pair = (e1, e2);
        let Some(owner) = self.owner(pair) else {
            return 0;
        };
        let conjugate = conjugate_pair(graph, owner);
        let hist = self.owned_hist_mut(owner).expect("paired histogram owner");
        let removed = hist.erase(&T::shrink(point, calc_offset(graph, e1)));
        if hist.empty() {
            self.remove_entry(conjugate);
            self.remove_entry(owner);
        }
        let removed = removed
            * if pair == conjugate_pair(graph, pair) {
                1
            } else {
                2
            };
        self.buffer.size -= removed;
        removed
    }

    pub fn remove_pair<M: DataMaster>(
        &mut self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
    ) -> usize {
        let pair = (e1, e2);
        let Some(histogram) = self.hist(pair) else {
            return 0;
        };
        let conjugate = conjugate_pair(graph, pair);
        let removed = histogram.size() * if pair == conjugate { 1 } else { 2 };
        self.remove_entry(conjugate);
        self.remove_entry(pair);
        self.buffer.size -= removed;
        removed
    }

    pub fn remove_edge<M: DataMaster>(&mut self, graph: &GraphCore<M>, edge: EdgeId) -> usize {
        let Some(row) = self.storage.get(&edge) else {
            return 0;
        };
        let neighbors: Vec<_> = row.keys().copied().collect();
        let size = self.size();
        for other in neighbors {
            self.remove_pair(graph, edge, other);
        }
        size - self.size()
    }

    pub fn get_edge<'a, M: DataMaster>(
        &'a self,
        graph: &'a GraphCore<M>,
        edge: EdgeId,
    ) -> EdgeProxy<'a, T, M> {
        EdgeProxy::new(graph, self, edge, false)
    }

    pub fn get_half<'a, M: DataMaster>(
        &'a self,
        graph: &'a GraphCore<M>,
        edge: EdgeId,
    ) -> EdgeProxy<'a, T, M> {
        EdgeProxy::new(graph, self, edge, true)
    }

    pub fn get<M: DataMaster>(
        &self,
        graph: &GraphCore<M>,
        e1: EdgeId,
        e2: EdgeId,
    ) -> HistProxy<'_, T> {
        self.hist((e1, e2))
            .map_or_else(HistProxy::empty_hist, |histogram| {
                HistProxy::new(histogram, calc_offset(graph, e1), false)
            })
    }

    pub fn contains_edge<M: DataMaster>(&self, graph: &GraphCore<M>, edge: EdgeId) -> bool {
        self.storage.contains_key(&edge) || self.storage.contains_key(&graph.conjugate_edge(edge))
    }

    pub fn contains_pair(&self, e1: EdgeId, e2: EdgeId) -> bool {
        self.owner((e1, e2)).is_some()
    }

    pub fn init<M: DataMaster>(&mut self, graph: &GraphCore<M>) {
        for edge in graph.edges() {
            self.add(graph, edge, edge, T::Expanded::default());
        }
    }

    pub fn verify_index<M: DataMaster>(&self, graph: &GraphCore<M>) -> io::Result<()> {
        let mut size = 0;
        for (&e1, row) in &self.storage {
            if row.is_empty() || !graph.contains_edge(e1) {
                return Err(invalid_index(
                    "paired index first edge is missing or has an empty row",
                ));
            }
            for &e2 in row.keys() {
                if !graph.contains_edge(e2) {
                    return Err(invalid_index("paired index second edge is missing"));
                }
                let histogram = self
                    .hist((e1, e2))
                    .ok_or_else(|| invalid_index("paired histogram owner is missing"))?;
                size += histogram.size();
            }
        }
        if size != self.size() {
            return Err(invalid_index("paired index size mismatch"));
        }
        Ok(())
    }
}

impl<T: IndexPointTraits> Default for PairedIndex<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: IndexPointTraits> Deref for PairedIndex<T> {
    type Target = PairedBuffer<T>;

    fn deref(&self) -> &Self::Target {
        &self.buffer
    }
}

impl<T: IndexPointTraits> DerefMut for PairedIndex<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.buffer
    }
}

pub type PairedInfoIndex = PairedIndex<PointTraits>;
pub type MutablePairedInfoIndex = PairedIndex<PointTraits>;
pub type UnclusteredPairedInfoIndex = PairedIndex<RawPointTraits>;

/// Optional registration for an index being maintained across graph edits.
pub struct PairedIndexHandler<T: IndexPointTraits> {
    index: Weak<RwLock<PairedIndex<T>>>,
}

impl<T: IndexPointTraits + 'static> PairedIndexHandler<T>
where
    T::Gapped: Send + Sync + 'static,
{
    pub fn attach<M: DataMaster>(
        graph: &mut ObservableGraph<M>,
        index: &Arc<RwLock<PairedIndex<T>>>,
    ) -> HandlerId {
        let handler = Self {
            index: Arc::downgrade(index),
        };
        graph.add_action_handler(GraphActionHandler::new("PairedIndexHandler", handler))
    }
}

impl<M: DataMaster, T: IndexPointTraits> ActionHandler<M> for PairedIndexHandler<T> {
    fn is_alive(&self) -> bool {
        self.index.strong_count() > 0
    }

    fn handle_delete_edge(&mut self, graph: &mut GraphCore<M>, edge: EdgeId) {
        if let Some(index) = self.index.upgrade() {
            index
                .write()
                .expect("paired index")
                .remove_edge(graph, edge);
        }
    }

    fn handle_merge(&mut self, graph: &mut GraphCore<M>, old: &[EdgeId], new: EdgeId) {
        let Some(index) = self.index.upgrade() else {
            return;
        };
        let mut index = index.write().expect("paired index");
        let mut shift = 0usize;
        let mut forbidden = BTreeSet::new();
        let mut shifts = BTreeMap::new();
        for &edge in old {
            shifts.insert(edge, shift);
            shift += graph.edge_length(edge);
            forbidden.insert(graph.conjugate_edge(edge));
        }

        for &edge in old {
            let mut to_add = Vec::new();
            for (next, hist) in index.get_edge(graph, edge) {
                if forbidden.contains(&next) {
                    continue;
                }
                let (next, neg_shift) = shifts.get(&next).map_or((next, 0), |&shift| (new, shift));
                let shift = (shifts[&edge] as f64 - neg_shift as f64) as f32;
                for point in hist {
                    let distance = point.distance() + shift;
                    if graph.edge_length(new) as f32 > distance && new != next {
                        continue;
                    }
                    to_add.push((next, point.with_distance(distance)));
                }
            }
            for (next, point) in to_add {
                index.add(graph, new, next, point);
            }
        }
    }
}

pub type PairedInfoIndexHandler = PairedIndexHandler<PointTraits>;
pub type PairedInfoIndicesHandler = Vec<PairedInfoIndexHandler>;

pub struct PairedIndices<T: IndexPointTraits> {
    data: Vec<PairedIndex<T>>,
}

impl<T: IndexPointTraits> PairedIndices<T> {
    pub fn new(library_count: usize) -> Self {
        Self {
            data: (0..library_count).map(|_| PairedIndex::new()).collect(),
        }
    }

    pub fn init<M: DataMaster>(&mut self, graph: &GraphCore<M>) {
        for index in &mut self.data {
            index.init(graph);
        }
    }

    pub fn clear(&mut self) {
        for index in &mut self.data {
            index.clear();
        }
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn as_slice(&self) -> &[PairedIndex<T>] {
        &self.data
    }

    pub fn as_mut_slice(&mut self) -> &mut [PairedIndex<T>] {
        &mut self.data
    }

    pub fn iter(&self) -> slice::Iter<'_, PairedIndex<T>> {
        self.data.iter()
    }

    pub fn iter_mut(&mut self) -> slice::IterMut<'_, PairedIndex<T>> {
        self.data.iter_mut()
    }

    pub fn bin_write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.size().write(stream)?;
        for index in &self.data {
            index.bin_write(stream)?;
        }
        Ok(())
    }

    pub fn bin_read<M: DataMaster, R: Read + ?Sized>(
        &mut self,
        graph: &GraphCore<M>,
        stream: &mut R,
    ) -> io::Result<()> {
        let size = usize::read(stream)?;
        if size != self.size() {
            return Err(invalid_index("paired index library count mismatch"));
        }
        let mut loaded = Self::new(size);
        for index in &mut loaded.data {
            index.bin_read(graph, stream)?;
        }
        *self = loaded;
        Ok(())
    }
}

impl<T: IndexPointTraits> Default for PairedIndices<T> {
    fn default() -> Self {
        Self::new(0)
    }
}

impl<T: IndexPointTraits> Index<usize> for PairedIndices<T> {
    type Output = PairedIndex<T>;

    fn index(&self, index: usize) -> &Self::Output {
        &self.data[index]
    }
}

impl<T: IndexPointTraits> IndexMut<usize> for PairedIndices<T> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.data[index]
    }
}

impl<'a, T: IndexPointTraits> IntoIterator for &'a PairedIndices<T> {
    type Item = &'a PairedIndex<T>;
    type IntoIter = slice::Iter<'a, PairedIndex<T>>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'a, T: IndexPointTraits> IntoIterator for &'a mut PairedIndices<T> {
    type Item = &'a mut PairedIndex<T>;
    type IntoIter = slice::IterMut<'a, PairedIndex<T>>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

pub type PairedInfoIndices = PairedIndices<PointTraits>;
pub type UnclusteredPairedInfoIndices = PairedIndices<RawPointTraits>;
