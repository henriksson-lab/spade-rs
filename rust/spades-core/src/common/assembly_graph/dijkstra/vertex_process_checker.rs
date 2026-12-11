// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::core::graph::VertexId;

pub trait ProcessChecker {
    fn check(&mut self, vertex: VertexId, distance: usize) -> bool;
}

pub struct VertexProcessChecker;

impl ProcessChecker for VertexProcessChecker {
    fn check(&mut self, _vertex: VertexId, _distance: usize) -> bool {
        true
    }
}

pub struct BoundProcessChecker {
    distance_bound: usize,
}

impl BoundProcessChecker {
    pub fn new(distance_bound: usize) -> Self {
        Self { distance_bound }
    }
}

impl ProcessChecker for BoundProcessChecker {
    fn check(&mut self, _vertex: VertexId, distance: usize) -> bool {
        distance <= self.distance_bound
    }
}

pub struct ZeroLengthProcessChecker;

impl ProcessChecker for ZeroLengthProcessChecker {
    fn check(&mut self, _vertex: VertexId, distance: usize) -> bool {
        distance == 0
    }
}

pub struct BoundedVertexTargetedProcessChecker {
    target_vertex: VertexId,
    target_reached: bool,
    distance_bound: usize,
}

impl BoundedVertexTargetedProcessChecker {
    pub fn new(target_vertex: VertexId, distance_bound: usize) -> Self {
        Self {
            target_vertex,
            target_reached: false,
            distance_bound,
        }
    }
}

impl ProcessChecker for BoundedVertexTargetedProcessChecker {
    fn check(&mut self, vertex: VertexId, distance: usize) -> bool {
        self.target_reached |= vertex == self.target_vertex;
        !self.target_reached && distance <= self.distance_bound
    }
}
