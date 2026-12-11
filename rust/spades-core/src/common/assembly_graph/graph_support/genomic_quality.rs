// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io;
use std::ptr;
use std::sync::{Arc, RwLock, Weak};

use crate::common::alignment::edge_index::{EdgeIndex, EdgeIndexView};
use crate::common::io::reads::read_stream::ReadStream;
use crate::common::io::reads::single_read::SingleRead;
use crate::common::math::xmath;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::sequence::Sequence;

use super::super::core::action_handlers::{ActionHandler, GraphActionHandler};
use super::super::core::debruijn_data::DeBruijnDataMaster;
use super::super::core::graph_core::{EdgeId, GraphCore, VertexId};
use super::super::core::observable_graph::{HandlerId, ObservableGraph};

type Graph = GraphCore<DeBruijnDataMaster>;
type QualityValues = BTreeMap<EdgeId, usize>;

pub struct EdgeQuality {
    quality: Arc<RwLock<QualityValues>>,
    k: usize,
}

impl EdgeQuality {
    pub fn new(graph_k: u32) -> Self {
        Self {
            quality: Arc::new(RwLock::new(BTreeMap::new())),
            k: graph_k as usize + 1,
        }
    }

    pub fn attach(&self, graph: &mut ObservableGraph<DeBruijnDataMaster>) -> HandlerId {
        debug_assert_eq!(self.k, graph.master().k() as usize + 1);
        graph.add_action_handler(GraphActionHandler::new(
            "EdgeQuality",
            EdgeQualityHandler(Arc::downgrade(&self.quality)),
        ))
    }

    fn fill_quality(
        &self,
        index: &EdgeIndexView<'_>,
        substitute: &mut impl FnMut(&RtSeq) -> RtSeq,
        genome: &Sequence,
        quality: &mut QualityValues,
    ) {
        if genome.size() < self.k {
            return;
        }
        let mut current: RtSeq = genome.start_runtime(self.k);
        current.shift_right_this(0);
        for i in self.k - 1..genome.size() {
            current.shift_left_this(genome.get(i));
            let normalized = substitute(&current);
            let (edge, _) = index.get(&normalized);
            if edge.is_valid() {
                add_count(quality, edge, 1);
            }
        }
    }

    pub fn fill_genome(
        &self,
        graph: &Graph,
        index: &EdgeIndex,
        mut substitute: impl FnMut(&RtSeq) -> RtSeq,
        genome: &Sequence,
    ) {
        let index = index.view(graph);
        let mut quality = BTreeMap::new();
        self.fill_quality(&index, &mut substitute, genome, &mut quality);
        self.fill_quality(
            &index,
            &mut substitute,
            &genome.reverse_complement(),
            &mut quality,
        );
        self.merge_counts(quality);
    }

    /// The mapper returns each edge and the size of its mapped range.
    pub fn fill_from_reads<I>(
        &self,
        mut map_read: impl FnMut(&SingleRead) -> I,
        stream: &mut ReadStream<'_, SingleRead>,
    ) -> io::Result<()>
    where
        I: IntoIterator<Item = (EdgeId, usize)>,
    {
        let mut quality = BTreeMap::new();
        let mut read = SingleRead::default();
        while !stream.eof() {
            stream.read(&mut read)?;
            for (edge, length) in map_read(&read) {
                add_count(&mut quality, edge, length);
            }
        }
        self.merge_counts(quality);
        Ok(())
    }

    pub fn fill_from_quality(&self, graph: &Graph, other: &Self, other_graph: &Graph) {
        assert!(ptr::eq(graph, other_graph));
        let quality = other
            .quality
            .read()
            .expect("edge quality lock poisoned")
            .clone();
        self.merge_counts(quality);
    }

    fn merge_counts(&self, counts: QualityValues) {
        let mut quality = self.quality.write().expect("edge quality lock poisoned");
        for (edge, count) in counts {
            add_count(&mut quality, edge, count);
        }
    }

    pub fn quality(&self, graph: &Graph, edge: EdgeId) -> f64 {
        self.quality
            .read()
            .expect("edge quality lock poisoned")
            .get(&edge)
            .map_or(0.0, |&count| count as f64 / graph.edge_length(edge) as f64)
    }

    pub fn add_quality(&self, graph: &Graph, edge: EdgeId, quality: f64) {
        let count = xmath::round(quality * graph.edge_length(edge) as f64) as usize;
        add_count(
            &mut self.quality.write().expect("edge quality lock poisoned"),
            edge,
            count,
        );
    }

    pub fn is_positive_quality(&self, graph: &Graph, edge: EdgeId) -> bool {
        xmath::gr(self.quality(graph, edge), 0.0)
    }

    pub fn is_zero_quality(&self, graph: &Graph, edge: EdgeId) -> bool {
        xmath::eq(self.quality(graph, edge), 0.0)
    }

    pub fn label_vertex(&self, _vertex: VertexId) -> String {
        String::new()
    }

    pub fn label_edge(&self, graph: &Graph, edge: EdgeId) -> String {
        let quality = self.quality(graph, edge);
        if quality == 0.0 {
            String::new()
        } else {
            format!("quality: {quality:.6}")
        }
    }

    pub fn clear(&self) {
        self.quality.write().expect("edge quality lock poisoned").clear();
    }

    pub fn positive_qual_edges(&self) -> BTreeSet<EdgeId> {
        self.quality
            .read()
            .expect("edge quality lock poisoned")
            .iter()
            .filter_map(|(&edge, &quality)| (quality > 0).then_some(edge))
            .collect()
    }
}

fn add_count(quality: &mut QualityValues, edge: EdgeId, count: usize) {
    let value = quality.entry(edge).or_default();
    *value = value.wrapping_add(count);
}

struct EdgeQualityHandler(Weak<RwLock<QualityValues>>);

impl EdgeQualityHandler {
    fn update(&self, apply: impl FnOnce(&mut QualityValues)) {
        if let Some(quality) = self.0.upgrade() {
            apply(&mut quality.write().expect("edge quality lock poisoned"));
        }
    }
}

impl ActionHandler<DeBruijnDataMaster> for EdgeQualityHandler {
    fn is_alive(&self) -> bool {
        self.0.strong_count() != 0
    }

    fn handle_delete_edge(&mut self, _graph: &mut Graph, edge: EdgeId) {
        self.update(|quality| {
            quality.remove(&edge);
        });
    }

    fn handle_merge(&mut self, _graph: &mut Graph, old: &[EdgeId], new: EdgeId) {
        self.update(|quality| {
            let merged = old.iter().fold(0_usize, |sum, &edge| {
                sum.wrapping_add(*quality.entry(edge).or_default())
            });
            add_count(quality, new, merged);
        });
    }

    fn handle_glue(&mut self, _graph: &mut Graph, new: EdgeId, first: EdgeId, second: EdgeId) {
        self.update(|quality| {
            let second = *quality.entry(second).or_default();
            add_count(quality, new, second);
            let first = *quality.entry(first).or_default();
            add_count(quality, new, first);
        });
    }

    fn handle_split(&mut self, graph: &mut Graph, old: EdgeId, first: EdgeId, second: EdgeId) {
        self.update(|quality| {
            let Some(&old_count) = quality.get(&old) else {
                return;
            };
            let fraction = |edge| {
                xmath::round(
                    old_count as f64 * graph.edge_length(edge) as f64
                        / graph.edge_length(old) as f64,
                )
                .max(1.0) as usize
            };
            quality.insert(first, fraction(first));
            if old == graph.conjugate_edge(old) {
                quality.insert(graph.conjugate_edge(first), fraction(first));
                quality.insert(graph.conjugate_edge(second), fraction(second));
            } else {
                quality.insert(second, fraction(second));
            }
        });
    }
}

type PositiveQualityHandler = fn(&Graph, &EdgeQuality, EdgeId);

/// Classifies removals and delegates the positive-quality cases to a callback.
pub struct QualityLoggingRemovalHandler<'a, F = PositiveQualityHandler> {
    quality_handler: &'a EdgeQuality,
    callback: F,
    black_removed: usize,
    total: usize,
    handle_all: bool,
}

impl<'a> QualityLoggingRemovalHandler<'a> {
    pub fn new(quality_handler: &'a EdgeQuality, handle_all: bool) -> Self {
        Self::with_positive_quality_handler(quality_handler, handle_all, |_, _, _| {})
    }
}

impl<'a, F: FnMut(&Graph, &EdgeQuality, EdgeId)> QualityLoggingRemovalHandler<'a, F> {
    pub fn with_positive_quality_handler(
        quality_handler: &'a EdgeQuality,
        handle_all: bool,
        callback: F,
    ) -> Self {
        Self {
            quality_handler,
            callback,
            black_removed: 0,
            total: 0,
            handle_all,
        }
    }

    pub fn handle_delete(&mut self, graph: &Graph, edge: EdgeId) {
        self.total = self.total.wrapping_add(1);
        if self.handle_all || self.quality_handler.is_positive_quality(graph, edge) {
            (self.callback)(graph, self.quality_handler, edge);
        } else {
            self.black_removed = self.black_removed.wrapping_add(1);
        }
    }

    pub fn quality_handler(&self) -> &EdgeQuality {
        self.quality_handler
    }

    pub fn total_removed(&self) -> usize {
        self.total
    }

    pub fn black_removed(&self) -> usize {
        self.black_removed
    }

    pub fn positive_removed(&self) -> usize {
        self.total.wrapping_sub(self.black_removed)
    }
}
