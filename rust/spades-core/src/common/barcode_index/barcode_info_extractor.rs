// Copyright (c) 2023-2025 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::{
    debruijn_data::DeBruijnDataMaster,
    graph_core::{EdgeId, GraphCore},
};

use super::barcode_index::{BarcodeId, FrameBarcodeIndex, FrameBarcodeInfo};

type Graph = GraphCore<DeBruijnDataMaster>;

pub struct FrameBarcodeIndexInfoExtractor<'a> {
    index: &'a FrameBarcodeIndex,
    graph: &'a Graph,
}

impl<'a> FrameBarcodeIndexInfoExtractor<'a> {
    pub fn new(index: &'a FrameBarcodeIndex, graph: &'a Graph) -> Self {
        Self { index, graph }
    }

    pub fn barcode_iter(
        &self,
        edge: EdgeId,
    ) -> impl Iterator<Item = (BarcodeId, &FrameBarcodeInfo)> {
        self.index
            .get_entry(edge)
            .distribution()
            .iter()
            .map(|(&id, info)| (id, info))
    }

    pub fn get_number_of_barcodes(&self, edge: EdgeId) -> usize {
        self.index.get_entry(edge).distribution().len()
    }

    pub fn get_shared_barcodes(&self, first: EdgeId, second: EdgeId) -> Vec<BarcodeId> {
        self.intersection(first, second)
            .map(|(barcode, _, _)| barcode)
            .collect()
    }

    pub fn get_number_of_shared_barcodes(&self, first: EdgeId, second: EdgeId) -> usize {
        self.intersection(first, second).count()
    }

    pub fn has_barcode(&self, edge: EdgeId, barcode: BarcodeId) -> bool {
        self.index
            .get_entry(edge)
            .distribution()
            .contains_key(&barcode)
    }

    pub fn average_barcode_coverage(&self, length_threshold: usize) -> f64 {
        let edges = self
            .graph
            .edges()
            .filter(|&edge| self.graph.edge_length(edge) > length_threshold);
        let (barcodes, long) = edges.fold((0, 0), |(sum, count), edge| {
            (sum + self.get_number_of_barcodes(edge), count + 1)
        });
        barcodes as f64 / long as f64
    }

    pub fn get_union_size(&self, first: EdgeId, second: EdgeId) -> usize {
        let tail = self.graph.conjugate_edge(first);
        let left = self.index.get_entry(tail).distribution();
        let right = self.index.get_entry(second).distribution();
        left.len()
            + right
                .keys()
                .filter(|barcode| !left.contains_key(barcode))
                .count()
    }

    pub fn get_intersection_size_normalized_by_union(&self, first: EdgeId, second: EdgeId) -> f64 {
        let union = self.get_union_size(first, second);
        if union == 0 {
            0.0
        } else {
            self.get_number_of_shared_barcodes(first, second) as f64 / union as f64
        }
    }

    pub fn get_intersection_size_normalized_by_second(&self, first: EdgeId, second: EdgeId) -> f64 {
        let size = self.get_number_of_barcodes(second);
        if size == 0 {
            0.0
        } else {
            self.get_number_of_shared_barcodes(first, second) as f64 / size as f64
        }
    }

    pub fn get_barcodes(&self, edge: EdgeId) -> impl Iterator<Item = BarcodeId> + '_ {
        self.barcode_iter(edge).map(|(id, _)| id)
    }

    fn intersection(
        &self,
        first: EdgeId,
        second: EdgeId,
    ) -> impl Iterator<Item = (BarcodeId, &FrameBarcodeInfo, &FrameBarcodeInfo)> {
        let second = self.index.get_entry(second).distribution();
        self.barcode_iter(first)
            .filter_map(|(id, left)| second.get(&id).map(|right| (id, left, right)))
    }

    fn get_info(&self, edge: EdgeId, barcode: BarcodeId) -> &FrameBarcodeInfo {
        &self.index.get_entry(edge).distribution()[&barcode]
    }

    pub fn get_number_of_reads(&self, edge: EdgeId, barcode: BarcodeId) -> usize {
        self.get_info(edge, barcode).get_count()
    }

    pub fn get_left_bin(&self, edge: EdgeId, barcode: BarcodeId) -> usize {
        self.get_info(edge, barcode).get_leftmost()
    }

    pub fn get_right_bin(&self, edge: EdgeId, barcode: BarcodeId) -> usize {
        self.get_info(edge, barcode).get_rightmost()
    }

    pub fn get_bin_length(&self, edge: EdgeId) -> usize {
        self.index.get_entry(edge).get_frame_size()
    }

    pub fn get_number_of_bins(&self, edge: EdgeId) -> usize {
        self.index.get_entry(edge).get_number_of_frames()
    }

    pub fn are_enough_shared_barcodes_with_filter(
        &self,
        first: EdgeId,
        second: EdgeId,
        shared_threshold: usize,
        count_threshold: usize,
        gap_threshold: usize,
    ) -> bool {
        self.shared_barcodes_with_filter(first, second, count_threshold, gap_threshold)
            .nth(shared_threshold)
            .is_some()
    }

    pub fn count_shared_barcodes_with_filter(
        &self,
        first: EdgeId,
        second: EdgeId,
        count_threshold: usize,
        gap_threshold: usize,
    ) -> usize {
        self.shared_barcodes_with_filter(first, second, count_threshold, gap_threshold)
            .count()
    }

    pub fn get_shared_barcodes_with_filter(
        &self,
        first: EdgeId,
        second: EdgeId,
        count_threshold: usize,
        gap_threshold: usize,
    ) -> Vec<BarcodeId> {
        self.shared_barcodes_with_filter(first, second, count_threshold, gap_threshold)
            .collect()
    }

    fn shared_barcodes_with_filter(
        &self,
        first: EdgeId,
        second: EdgeId,
        count_threshold: usize,
        gap_threshold: usize,
    ) -> impl Iterator<Item = BarcodeId> {
        let first_length = self.graph.edge_length(first);
        let second_length = self.graph.edge_length(second);
        self.intersection(first, second)
            .filter_map(move |(id, left, right)| {
                let at_end = first_length <= gap_threshold
                    || self.get_max_pos(first, id) + gap_threshold > first_length;
                let at_start =
                    second_length <= gap_threshold || self.get_min_pos(second, id) < gap_threshold;
                let enough =
                    left.get_count() >= count_threshold && right.get_count() >= count_threshold;
                (at_end && at_start && enough).then_some(id)
            })
    }

    pub fn get_barcodes_from_head(
        &self,
        edge: EdgeId,
        count_threshold: usize,
        right: usize,
    ) -> Vec<BarcodeId> {
        self.get_barcodes_and_counts_from_head(edge, count_threshold, right)
            .into_iter()
            .map(|(id, _)| id)
            .collect()
    }

    pub fn get_barcodes_and_counts_from_head(
        &self,
        edge: EdgeId,
        count_threshold: usize,
        right: usize,
    ) -> Vec<(BarcodeId, usize)> {
        let frame_size = self.get_bin_length(edge);
        self.barcode_iter(edge)
            .filter_map(|(id, info)| {
                let left = info.get_leftmost() * frame_size;
                let reads = info.get_count();
                (left <= right && reads >= count_threshold).then_some((id, reads))
            })
            .collect()
    }

    pub fn get_barcodes_from_range(
        &self,
        edge: EdgeId,
        count_threshold: usize,
        left: usize,
        right: usize,
    ) -> Vec<BarcodeId> {
        let frame_size = self.get_bin_length(edge);
        self.barcode_iter(edge)
            .filter_map(|(id, info)| {
                let start = info.get_leftmost() * frame_size;
                let end = info.get_rightmost() * frame_size;
                (start <= right && end >= left && info.get_count() >= count_threshold).then_some(id)
            })
            .collect()
    }

    pub fn get_min_pos(&self, edge: EdgeId, barcode: BarcodeId) -> usize {
        self.get_left_bin(edge, barcode) * self.get_bin_length(edge)
    }

    pub fn get_max_pos(&self, edge: EdgeId, barcode: BarcodeId) -> usize {
        self.get_right_bin(edge, barcode) * self.get_bin_length(edge)
    }
}
