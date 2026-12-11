// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};

use crate::common::barcode_index::barcode_index::BarcodeId;

use super::scaffold_vertex::ScaffoldVertex;

pub type SimpleVertexEntry = BTreeSet<BarcodeId>;
pub type SimpleScaffoldVertexIndex = ScaffoldVertexIndex<SimpleVertexEntry>;

pub struct ScaffoldVertexIndex<E> {
    entries: BTreeMap<ScaffoldVertex, E>,
    conjugates: BTreeMap<ScaffoldVertex, ScaffoldVertex>,
}

impl<E> Default for ScaffoldVertexIndex<E> {
    fn default() -> Self {
        Self {
            entries: BTreeMap::new(),
            conjugates: BTreeMap::new(),
        }
    }
}

impl<E> ScaffoldVertexIndex<E> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn get_head_entry(&self, vertex: &ScaffoldVertex) -> &E {
        &self.entries[vertex]
    }

    pub fn get_tail_entry(&self, vertex: &ScaffoldVertex) -> &E {
        self.get_head_entry(&self.conjugates[vertex])
    }

    pub fn contains(&self, vertex: &ScaffoldVertex) -> bool {
        self.entries.contains_key(vertex)
    }

    pub(super) fn insert_entry(
        &mut self,
        vertex: ScaffoldVertex,
        conjugate: ScaffoldVertex,
        entry: E,
    ) {
        self.conjugates.entry(vertex.clone()).or_insert(conjugate);
        self.entries.entry(vertex).or_insert(entry);
    }
}

pub struct SimpleScaffoldVertexIndexInfoExtractor {
    index: SimpleScaffoldVertexIndex,
}

impl SimpleScaffoldVertexIndexInfoExtractor {
    pub fn new(index: SimpleScaffoldVertexIndex) -> Self {
        Self { index }
    }

    pub fn get_intersection(
        &self,
        first: &ScaffoldVertex,
        second: &ScaffoldVertex,
    ) -> SimpleVertexEntry {
        self.get_tail_entry(first)
            .intersection(self.get_head_entry(second))
            .copied()
            .collect()
    }

    pub fn get_intersection_size(&self, first: &ScaffoldVertex, second: &ScaffoldVertex) -> usize {
        self.get_tail_entry(first)
            .intersection(self.get_head_entry(second))
            .count()
    }

    pub fn get_triple_intersection_size(
        &self,
        first: &ScaffoldVertex,
        second: &ScaffoldVertex,
        third: &ScaffoldVertex,
    ) -> usize {
        self.get_head_entry(second)
            .intersection(&self.get_intersection(first, third))
            .count()
    }

    pub fn get_head_entry(&self, vertex: &ScaffoldVertex) -> &SimpleVertexEntry {
        self.index.get_head_entry(vertex)
    }

    pub fn get_tail_entry(&self, vertex: &ScaffoldVertex) -> &SimpleVertexEntry {
        self.index.get_tail_entry(vertex)
    }

    pub fn get_head_size(&self, vertex: &ScaffoldVertex) -> usize {
        self.get_head_entry(vertex).len()
    }

    pub fn get_tail_size(&self, vertex: &ScaffoldVertex) -> usize {
        self.get_tail_entry(vertex).len()
    }
}
