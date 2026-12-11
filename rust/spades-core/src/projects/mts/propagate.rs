// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io;

use crate::common::alignment::{
    sequence_mapper::BasicSequenceMapper, sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    graph_support::basic_edge_conditions::EdgeCondition,
    paths::path_processor::{AdapterCallback, PathProcessor},
};
use crate::common::io::reads::{io_helper::SingleStream, single_read::SingleRead};
use crate::common::math::xmath;
use crate::common::modules::simplification::tip_clipper::TipCondition;
use crate::common::paired_info::index_point::IndexPoint;
use crate::common::pipeline::{graph_pack::GraphPack, sequence_mapper_gp_api::mapper_instance};

use super::{annotation::EdgeAnnotation, formats::BinId};

pub const EDGE_LENGTH_THRESHOLD: usize = 2000;
const EDGE_UPPER_THRESHOLD: usize = 3000;

pub trait EdgeAnnotationPropagator {
    fn graph(&self) -> &Graph;
    fn edge_length_threshold(&self) -> usize;
    fn edge_upper_threshold(&self) -> usize;
    fn propagate_edges(&mut self, edges: &BTreeSet<EdgeId>) -> io::Result<BTreeSet<EdgeId>>;

    fn propagate(
        &mut self,
        annotation: &EdgeAnnotation,
    ) -> io::Result<BTreeMap<BinId, BTreeSet<EdgeId>>> {
        let mut result = BTreeMap::new();
        for bin in annotation.interesting_bins() {
            let initial = annotation.edges_of_bin(self.graph(), bin, self.edge_length_threshold());
            let mut propagated = self.propagate_edges(&initial)?;
            propagated.retain(|&edge| {
                self.graph().edge_length(edge) <= self.edge_upper_threshold()
                    && !initial.contains(&edge)
            });
            result.insert(bin.clone(), propagated);
        }
        Ok(result)
    }
}

pub struct ConnectingPathPropagator<'a> {
    graph: &'a Graph,
    length_threshold: usize,
    path_length_threshold: usize,
    path_edge_count: usize,
}

impl<'a> ConnectingPathPropagator<'a> {
    pub fn new(
        graph: &'a Graph,
        length_threshold: usize,
        path_length_threshold: usize,
        path_edge_count: usize,
    ) -> Self {
        Self {
            graph,
            length_threshold,
            path_length_threshold,
            path_edge_count,
        }
    }

    fn collect_edge_starts(&self, edges: &BTreeSet<EdgeId>) -> BTreeSet<VertexId> {
        edges
            .iter()
            .map(|&edge| self.graph.edge_start(edge))
            .collect()
    }
}

impl EdgeAnnotationPropagator for ConnectingPathPropagator<'_> {
    fn graph(&self) -> &Graph {
        self.graph
    }

    fn edge_length_threshold(&self) -> usize {
        self.length_threshold
    }

    fn edge_upper_threshold(&self) -> usize {
        EDGE_UPPER_THRESHOLD
    }

    fn propagate_edges(&mut self, edges: &BTreeSet<EdgeId>) -> io::Result<BTreeSet<EdgeId>> {
        let starts = self.collect_edge_starts(edges);
        let mut answer = BTreeSet::new();
        for &edge in edges {
            let paths = PathProcessor::new(
                self.graph,
                self.graph.edge_end(edge),
                self.path_length_threshold,
                PathProcessor::MAX_DIJKSTRA_VERTICES,
            );
            for &vertex in &starts {
                let mut callback =
                    AdapterCallback::new(|path: &[EdgeId]| answer.extend(path), true);
                paths.process(
                    vertex,
                    0,
                    self.path_length_threshold,
                    &mut callback,
                    self.path_edge_count,
                );
            }
        }
        Ok(answer)
    }
}

pub struct PairedInfoPropagator<'a> {
    pack: &'a GraphPack,
    length_threshold: usize,
    upper_threshold: usize,
    weight_threshold: f32,
}

impl<'a> PairedInfoPropagator<'a> {
    pub fn new(
        pack: &'a GraphPack,
        length_threshold: usize,
        upper_threshold: usize,
        weight_threshold: f32,
    ) -> Self {
        Self {
            pack,
            length_threshold,
            upper_threshold,
            weight_threshold,
        }
    }
}

impl EdgeAnnotationPropagator for PairedInfoPropagator<'_> {
    fn graph(&self) -> &Graph {
        &self.pack.graph
    }

    fn edge_length_threshold(&self) -> usize {
        self.length_threshold
    }

    fn edge_upper_threshold(&self) -> usize {
        self.upper_threshold
    }

    fn propagate_edges(&mut self, edges: &BTreeSet<EdgeId>) -> io::Result<BTreeSet<EdgeId>> {
        let mut answer = BTreeSet::new();
        for &edge in edges {
            for index in self.pack.clustered_indices.iter() {
                for (other, histogram) in index.get_edge(self.graph(), edge).iter() {
                    if edge != other
                        && histogram
                            .iter()
                            .any(|point| xmath::ge(point.weight(), self.weight_threshold))
                    {
                        answer.insert(other);
                    }
                }
            }
        }
        Ok(answer)
    }
}

pub struct ContigPropagator<'a> {
    graph: &'a Graph,
    contigs: &'a mut SingleStream,
    mapper: BasicSequenceMapper<'a>,
}

impl<'a> ContigPropagator<'a> {
    pub fn new(pack: &'a GraphPack, contigs: &'a mut SingleStream) -> Self {
        Self {
            graph: &pack.graph,
            contigs,
            mapper: mapper_instance(pack),
        }
    }
}

impl EdgeAnnotationPropagator for ContigPropagator<'_> {
    fn graph(&self) -> &Graph {
        self.graph
    }

    fn edge_length_threshold(&self) -> usize {
        EDGE_LENGTH_THRESHOLD
    }

    fn edge_upper_threshold(&self) -> usize {
        EDGE_UPPER_THRESHOLD
    }

    fn propagate_edges(&mut self, edges: &BTreeSet<EdgeId>) -> io::Result<BTreeSet<EdgeId>> {
        self.contigs.reset()?;
        let mut answer = BTreeSet::new();
        let mut contig = SingleRead::default();
        while !self.contigs.eof() {
            self.contigs.read(&mut contig)?;
            let mapping = self.mapper.map_read(&contig, false);
            let path = mapping.simple_path();
            if path.iter().any(|edge| edges.contains(edge)) {
                answer.extend(path);
            }
        }
        Ok(answer)
    }
}

pub struct TipPropagator<'a> {
    graph: &'a Graph,
    length_threshold: usize,
}

impl<'a> TipPropagator<'a> {
    pub fn new(graph: &'a Graph, length_threshold: usize) -> Self {
        Self {
            graph,
            length_threshold,
        }
    }
}

impl EdgeAnnotationPropagator for TipPropagator<'_> {
    fn graph(&self) -> &Graph {
        self.graph
    }

    fn edge_length_threshold(&self) -> usize {
        self.length_threshold
    }

    fn edge_upper_threshold(&self) -> usize {
        EDGE_UPPER_THRESHOLD
    }

    fn propagate_edges(&mut self, edges: &BTreeSet<EdgeId>) -> io::Result<BTreeSet<EdgeId>> {
        let mut answer = BTreeSet::new();
        for &edge in edges {
            let vertex = self.graph.edge_end(edge);
            if self
                .graph
                .outgoing_edges(vertex)
                .any(|other| edges.contains(&other))
            {
                answer.extend(
                    self.graph
                        .incident_edges(vertex)
                        .into_iter()
                        .filter(|&tip| {
                            !edges.contains(&tip) && TipCondition.check(self.graph, tip)
                        }),
                );
            }
        }
        Ok(answer)
    }
}

pub struct AnnotationChecker<'a> {
    graph: &'a Graph,
    length_threshold: usize,
}

impl<'a> AnnotationChecker<'a> {
    pub fn new(graph: &'a Graph, length_threshold: usize) -> Self {
        Self {
            graph,
            length_threshold,
        }
    }

    pub fn check(&self, annotation: &EdgeAnnotation, bin: &str, edges: &BTreeSet<EdgeId>) -> usize {
        edges
            .iter()
            .filter(|&&edge| {
                self.graph.edge_length(edge) >= self.length_threshold
                    && annotation.annotation(edge).any(|other| other != bin)
            })
            .count()
    }
}

pub struct AnnotationPropagator<'a> {
    pack: &'a GraphPack,
    length_threshold: usize,
}

impl<'a> AnnotationPropagator<'a> {
    pub fn new(pack: &'a GraphPack, length_threshold: usize) -> Self {
        Self {
            pack,
            length_threshold,
        }
    }

    pub fn run(&self, annotation: &mut EdgeAnnotation) -> io::Result<()> {
        let graph = &self.pack.graph;
        let mut paths = ConnectingPathPropagator::new(graph, self.length_threshold, 8000, 10);
        let mut pairs = PairedInfoPropagator::new(self.pack, self.length_threshold, 100500, 10.0);
        let stages: [&mut dyn EdgeAnnotationPropagator; 2] = [&mut paths, &mut pairs];
        for stage in stages {
            for (bin, edges) in stage.propagate(annotation)? {
                annotation.stick_annotation_to_edges(graph, &edges, &bin);
            }
        }
        Ok(())
    }
}
