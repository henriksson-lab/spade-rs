// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::collections::BTreeMap;

pub use crate::common::alignment::gap_info::GapDescription;
use crate::common::assembly_graph::core::graph::EdgeId;

#[repr(i32)]
pub enum InvalidColors {
    UndefColor = -1,
    DeletedColor = -2,
}

#[derive(Clone, Copy, Debug)]
pub struct MappingInstance {
    pub edge_position: i32,
    pub read_position: i32,
    pub quality: i32,
}

impl MappingInstance {
    pub fn new(edge_position: i32, read_position: i32, quality: i32) -> Self {
        Self {
            edge_position,
            read_position,
            quality,
        }
    }

    pub fn is_unique(&self) -> bool {
        self.quality == 1
    }

    pub fn str(&self) -> String {
        format!(
            "E: {} R: {} Q: {}",
            self.edge_position, self.read_position, self.quality
        )
    }
}

impl PartialEq for MappingInstance {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for MappingInstance {}

impl PartialOrd for MappingInstance {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for MappingInstance {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.edge_position, self.read_position).cmp(&(other.edge_position, other.read_position))
    }
}

pub struct ReadPositionComparator;

impl ReadPositionComparator {
    pub fn compare(first: &MappingInstance, second: &MappingInstance) -> Ordering {
        (first.read_position, first.edge_position)
            .cmp(&(second.read_position, second.edge_position))
    }

    pub fn less(first: &MappingInstance, second: &MappingInstance) -> bool {
        Self::compare(first, second).is_lt()
    }
}

#[derive(Clone, Debug)]
pub struct QualityRange {
    pub last_trustable_index: usize,
    pub first_trustable_index: usize,
    pub average_read_position: usize,
    pub average_edge_position: usize,
    pub edge_id: EdgeId,
    pub sorted_positions: Vec<MappingInstance>,
    pub size: i32,
    pub quality: f64,
}

impl QualityRange {
    pub fn new(
        edge_id: EdgeId,
        edge_start_pos: usize,
        edge_end_pos: usize,
        read_start_pos: usize,
        read_end_pos: usize,
        quality: f64,
    ) -> Self {
        assert!(
            edge_start_pos < edge_end_pos,
            "range size should be positive"
        );
        Self {
            last_trustable_index: 1,
            first_trustable_index: 0,
            average_read_position: read_start_pos.wrapping_add(read_end_pos) / 2,
            average_edge_position: edge_start_pos.wrapping_add(edge_end_pos) / 2,
            edge_id,
            sorted_positions: vec![
                MappingInstance::new(edge_start_pos as i32, read_start_pos as i32, 1),
                MappingInstance::new(edge_end_pos as i32, read_end_pos as i32, 1),
            ],
            size: (edge_end_pos - edge_start_pos) as i32,
            quality,
        }
    }

    pub fn can_follow(&self, other: &Self) -> bool {
        other.sorted_positions[other.last_trustable_index].read_position
            < self.sorted_positions[self.first_trustable_index].read_position
    }

    pub fn str(&self) -> String {
        let start = self.sorted_positions[self.first_trustable_index];
        let end = self.sorted_positions[self.last_trustable_index];
        format!(
            "Edge: {} on edge: {} - {};on read: {} - {};size {}",
            self.edge_id,
            start.edge_position,
            end.edge_position,
            start.read_position,
            end.read_position,
            self.size,
        )
    }
}

impl PartialEq for QualityRange {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for QualityRange {}

impl PartialOrd for QualityRange {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for QualityRange {
    fn cmp(&self, other: &Self) -> Ordering {
        (
            self.average_read_position,
            self.edge_id,
            &self.sorted_positions,
        )
            .cmp(&(
                other.average_read_position,
                other.edge_id,
                &other.sorted_positions,
            ))
    }
}

#[derive(Default)]
pub struct StatsCounter {
    pub path_len_in_edges: BTreeMap<usize, usize>,
    pub subreads_length: Vec<usize>,
    pub total_len: usize,
    pub reads_with_conjugate: usize,
    pub subreads_count: usize,
    pub seeds_percentage: BTreeMap<usize, usize>,
}

impl StatsCounter {
    pub fn add_storage(&mut self, other: &Self) {
        self.total_len += other.total_len;
        self.reads_with_conjugate += other.reads_with_conjugate;
        self.subreads_length
            .extend_from_slice(&other.subreads_length);
        for (&length, &count) in &other.path_len_in_edges {
            *self.path_len_in_edges.entry(length).or_default() += count;
        }
        for (&percentage, &count) in &other.seeds_percentage {
            *self.seeds_percentage.entry(percentage).or_default() += count;
        }
    }

    pub fn report(&self) -> f64 {
        let total: usize = self.seeds_percentage.values().sum();
        let mut current = 0;
        let mut percentage = 0;
        for (&percent, &count) in &self.seeds_percentage {
            current += count;
            percentage = percent;
            if current * 2 > total {
                break;
            }
        }
        percentage as f64 * 0.001
    }
}
