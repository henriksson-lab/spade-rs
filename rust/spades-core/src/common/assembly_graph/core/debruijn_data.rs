// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use super::graph_core::{DataMaster, LinkId};
use super::observable_graph::GraphOperations;
use crate::common::sequence::{sequence::Sequence, sequence_tools::merge_overlapping_sequences};

#[derive(Clone, Default)]
pub struct OverlapStorage {
    links: Vec<LinkId>,
}

impl OverlapStorage {
    pub fn from_links(links: Vec<LinkId>) -> Self {
        Self { links }
    }

    pub fn add_links(&mut self, links: impl IntoIterator<Item = LinkId>) {
        self.links.extend(links);
    }

    pub fn add_link(&mut self, link: LinkId) {
        self.links.push(link);
    }

    pub fn links(&self) -> &[LinkId] {
        &self.links
    }

    pub fn links_mut(&mut self) -> &mut Vec<LinkId> {
        &mut self.links
    }

    pub fn move_links(&mut self) -> Vec<LinkId> {
        std::mem::take(&mut self.links)
    }

    pub fn clear(&mut self) {
        self.links.clear();
    }
}

#[derive(Clone)]
enum Overlap {
    Complex(OverlapStorage),
    Explicit(u32),
}

#[derive(Clone)]
pub struct DeBruijnVertexData {
    overlap: Overlap,
}

impl DeBruijnVertexData {
    pub fn from_links(links: Vec<LinkId>) -> Self {
        Self {
            overlap: Overlap::Complex(OverlapStorage::from_links(links)),
        }
    }

    pub fn new(overlap: u32) -> Self {
        Self {
            overlap: Overlap::Explicit(overlap),
        }
    }

    pub fn set_overlap(&mut self, overlap: u32) {
        self.overlap = Overlap::Explicit(overlap);
    }

    pub fn overlap(&self) -> u32 {
        match self.overlap {
            Overlap::Explicit(overlap) => overlap,
            // PointerSumType::get returns a zero value for a different tag.
            Overlap::Complex(_) => 0,
        }
    }

    pub fn links(&self) -> &[LinkId] {
        self.complex_overlap().links()
    }

    pub fn links_mut(&mut self) -> &mut Vec<LinkId> {
        self.complex_overlap_mut().links_mut()
    }

    pub fn move_links(&mut self) -> Vec<LinkId> {
        self.complex_overlap_mut().move_links()
    }

    pub fn clear_links(&mut self) {
        self.complex_overlap_mut().clear();
    }

    pub fn add_link(&mut self, link: LinkId) {
        self.complex_overlap_mut().add_link(link);
    }

    pub fn add_links(&mut self, links: &[LinkId]) {
        self.complex_overlap_mut().add_links(links.iter().copied());
    }

    pub fn has_complex_overlap(&self) -> bool {
        matches!(self.overlap, Overlap::Complex(_))
    }

    pub fn complex_overlap(&self) -> &OverlapStorage {
        match &self.overlap {
            Overlap::Complex(overlap) => overlap,
            Overlap::Explicit(_) => panic!("expected a vertex with complex overlap"),
        }
    }

    pub fn complex_overlap_mut(&mut self) -> &mut OverlapStorage {
        match &mut self.overlap {
            Overlap::Complex(overlap) => overlap,
            Overlap::Explicit(_) => panic!("expected a vertex with complex overlap"),
        }
    }
}

#[derive(Default)]
pub struct CoverageData {
    coverage: u32,
}

impl CoverageData {
    pub fn inc_coverage(&mut self, value: i32) {
        debug_assert!(value >= 0 || self.coverage > value.unsigned_abs());
        self.coverage = self.coverage.wrapping_add_signed(value);
    }

    pub fn set_coverage(&mut self, coverage: u32) {
        self.coverage = coverage;
    }

    pub fn coverage(&self) -> u32 {
        self.coverage
    }
}

pub struct DeBruijnEdgeData {
    coverage: CoverageData,
    flanking_cov: CoverageData,
    nucls: Sequence,
}

impl DeBruijnEdgeData {
    pub fn new(nucls: Sequence) -> Self {
        Self {
            coverage: CoverageData::default(),
            flanking_cov: CoverageData::default(),
            nucls,
        }
    }

    pub fn nucls(&self) -> &Sequence {
        &self.nucls
    }

    pub fn inc_raw_coverage(&mut self, value: i32) {
        self.coverage.inc_coverage(value);
    }

    pub fn set_raw_coverage(&mut self, coverage: u32) {
        self.coverage.set_coverage(coverage);
    }

    pub fn raw_coverage(&self) -> u32 {
        self.coverage.coverage()
    }

    pub fn inc_flanking_coverage(&mut self, value: i32) {
        self.flanking_cov.inc_coverage(value);
    }

    pub fn set_flanking_coverage(&mut self, coverage: u32) {
        self.flanking_cov.set_coverage(coverage);
    }

    pub fn flanking_coverage(&self) -> u32 {
        self.flanking_cov.coverage()
    }

    pub fn size(&self) -> usize {
        self.nucls.size()
    }
}

impl Clone for DeBruijnEdgeData {
    /// Matches C++ `DeBruijnEdgeData::clone`, which copies the sequence and
    /// initializes both coverage values to zero.
    fn clone(&self) -> Self {
        Self::new(self.nucls.clone())
    }
}

#[derive(Clone)]
pub struct DeBruijnDataMaster {
    k: u32,
}

impl DeBruijnDataMaster {
    pub fn new(k: u32) -> Self {
        Self { k }
    }

    pub fn conjugate_vertex_with(
        &self,
        data: &DeBruijnVertexData,
        conjugate: impl FnMut(LinkId) -> LinkId,
    ) -> DeBruijnVertexData {
        if !data.has_complex_overlap() || data.links().is_empty() {
            return data.clone();
        }
        DeBruijnVertexData::from_links(data.links().iter().copied().map(conjugate).collect())
    }

    pub fn k(&self) -> u32 {
        self.k
    }

    pub fn set_k(&mut self, k: u32) {
        self.k = k;
    }
}

impl DataMaster for DeBruijnDataMaster {
    type VertexData = DeBruijnVertexData;
    type EdgeData = DeBruijnEdgeData;

    fn conjugate_vertex(&self, data: &Self::VertexData) -> Self::VertexData {
        assert!(
            !data.has_complex_overlap() || data.links().is_empty(),
            "conjugate overlap data has to be provided separately for complex vertices"
        );
        data.clone()
    }

    fn conjugate_edge(&self, data: &Self::EdgeData) -> Self::EdgeData {
        DeBruijnEdgeData::new(data.nucls().reverse_complement())
    }

    fn is_self_conjugate(&self, data: &Self::EdgeData) -> bool {
        *data.nucls() == data.nucls().reverse_complement()
    }

    fn vertex_length(&self, data: &Self::VertexData) -> usize {
        data.overlap() as usize
    }

    fn edge_length(&self, data: &Self::EdgeData) -> usize {
        data.nucls().size().wrapping_sub(self.k as usize)
    }
}

impl GraphOperations for DeBruijnDataMaster {
    fn overlap(&self, data: &Self::VertexData) -> u32 {
        data.overlap()
    }

    fn merge_data(
        &self,
        edges: &[&Self::EdgeData],
        overlaps: &[u32],
        safe_merging: bool,
    ) -> Self::EdgeData {
        let sequences: Vec<_> = edges.iter().map(|edge| edge.nucls().clone()).collect();
        DeBruijnEdgeData::new(merge_overlapping_sequences(
            &sequences,
            overlaps,
            safe_merging,
        ))
    }

    fn split_data(
        &self,
        edge: &Self::EdgeData,
        position: usize,
        self_conjugate: bool,
    ) -> (Self::VertexData, Self::EdgeData, Self::EdgeData) {
        let nucls = edge.nucls();
        let mut end = nucls.size();
        if self_conjugate {
            debug_assert!(position < end);
            end -= position;
        }
        (
            DeBruijnVertexData::new(self.k),
            DeBruijnEdgeData::new(nucls.subseq(0, position + self.k as usize)),
            DeBruijnEdgeData::new(nucls.subseq(position, end)),
        )
    }

    fn glue_data(&self, _: &Self::EdgeData, second: &Self::EdgeData) -> Self::EdgeData {
        second.clone()
    }
}
