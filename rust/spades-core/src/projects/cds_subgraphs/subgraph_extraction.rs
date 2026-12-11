// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io;

use crate::common::alignment::{
    sequence_mapper::{ReadPathFinder, check_contiguous},
    sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::{
    components::graph_component::GraphComponent,
    core::graph::{EdgeId, Graph, VertexId},
    dijkstra::dijkstra_helper::{create_backward_bounded_dijkstra, create_bounded_dijkstra},
    paths::path_utils::{path_length, path_sequence},
};
use crate::common::io::reads::single_read::SingleRead;
use crate::common::math::xmath;
use crate::common::sequence::sequence::Sequence;

use super::stop_condon_finder::{CodonFinder, EdgePath, GraphPos, RC_STOP_CODONS, STOP_CODONS};

pub type DistInfo = HashMap<GraphPos, usize>;
type Naming<'a> = dyn Fn(&Graph, EdgeId) -> String + 'a;

pub(crate) fn rounded_product(length: usize, factor: f64) -> usize {
    xmath::round(length as f64 * factor) as usize
}

pub struct MinDistRelevantComponentFinder<'a> {
    graph: &'a Graph,
    naming: &'a Naming<'a>,
    max_length_coefficient: f64,
}

impl<'a> MinDistRelevantComponentFinder<'a> {
    pub fn new(graph: &'a Graph, naming: &'a Naming<'a>, max_length_coefficient: f64) -> Self {
        Self {
            graph,
            naming,
            max_length_coefficient,
        }
    }

    fn max_dist(distances: &DistInfo) -> usize {
        distances.values().max().copied().unwrap_or_default()
    }

    fn min_exit_dist(
        starts: &DistInfo,
        ends: &DistInfo,
        base_distance: &impl Fn(GraphPos, GraphPos) -> usize,
    ) -> Option<usize> {
        let mut min_end_distance = None;
        for (&start, &start_distance) in starts {
            for (&end, &end_distance) in ends {
                if base_distance(start, end) >= start_distance + end_distance {
                    min_end_distance = Some(
                        min_end_distance
                            .map_or(end_distance, |distance: usize| distance.min(end_distance)),
                    );
                }
            }
        }
        min_end_distance
    }

    fn check_connected_to(&self, vertex: VertexId, vertices: &BTreeSet<VertexId>) -> bool {
        self.graph
            .incoming_edges(vertex)
            .any(|edge| vertices.contains(&self.graph.edge_start(edge)))
    }

    pub fn relevant_component(
        &self,
        cds_length_estimate: usize,
        base_length: usize,
        starts: &DistInfo,
        ends: &DistInfo,
    ) -> GraphComponent<'a> {
        assert!(!starts.is_empty() && !ends.is_empty());
        const MAX_VERTEX_BOUND: usize = 10000;
        let mut start_distances: HashMap<VertexId, DistInfo> = HashMap::new();
        let mut end_distances: HashMap<VertexId, DistInfo> = HashMap::new();
        let max_cds_len = rounded_product(cds_length_estimate, self.max_length_coefficient);
        let global_bound = rounded_product(
            Self::max_dist(starts).max(Self::max_dist(ends)) + base_length,
            self.max_length_coefficient,
        );
        let mut forward = create_bounded_dijkstra(self.graph, global_bound, MAX_VERTEX_BOUND);
        for &position in starts.keys() {
            let (edge, offset) = position;
            forward.run(self.graph.edge_end(edge));
            for vertex in forward.reached_vertices() {
                let distance = forward.get_distance(vertex) + self.graph.edge_length(edge) - offset;
                start_distances
                    .entry(vertex)
                    .or_default()
                    .insert(position, distance);
            }
        }
        let mut backward =
            create_backward_bounded_dijkstra(self.graph, global_bound, MAX_VERTEX_BOUND);
        for &position in ends.keys() {
            let (edge, offset) = position;
            backward.run(self.graph.edge_start(edge));
            for vertex in backward.reached_vertices() {
                let distance = backward.get_distance(vertex) + offset;
                end_distances
                    .entry(vertex)
                    .or_default()
                    .insert(position, distance);
            }
        }

        let base_distance = |start, end| {
            rounded_product(
                starts[&start] + ends[&end] + base_length,
                self.max_length_coefficient,
            )
        };
        let mut dist_vertices = Vec::new();
        for (vertex, start_distance) in &start_distances {
            if let Some(distance) = end_distances.get(vertex).and_then(|end_distance| {
                Self::min_exit_dist(start_distance, end_distance, &base_distance)
            }) {
                dist_vertices.push((distance, *vertex));
            }
        }
        for &(edge, _) in starts.keys() {
            dist_vertices.push((usize::MAX, self.graph.edge_start(edge)));
        }
        dist_vertices.sort_unstable();
        let within_cds_limit: BTreeSet<_> = dist_vertices
            .iter()
            .filter_map(|&(distance, vertex)| (distance < max_cds_len).then_some(vertex))
            .collect();
        let component = GraphComponent::from_vertices(self.graph, &within_cds_limit, false, "");
        let mut revised_edges = component.edges().clone();
        for (distance, vertex) in dist_vertices {
            if distance >= max_cds_len {
                revised_edges.extend(
                    self.graph
                        .outgoing_edges(vertex)
                        .filter(|&edge| within_cds_limit.contains(&self.graph.edge_end(edge))),
                );
            }
        }
        for (&(edge, offset), &distance) in ends {
            if base_length + distance < max_cds_len {
                if !self.check_connected_to(self.graph.edge_start(edge), &within_cds_limit) {
                    eprintln!(
                        "Stop-codon edge {} is disconnected from the component interior",
                        (self.naming)(self.graph, edge)
                    );
                }
                revised_edges.insert(edge);
            } else {
                eprintln!(
                    "Stop codon on {} at {offset} exceeds the CDS length bound",
                    (self.naming)(self.graph, edge)
                );
            }
        }
        GraphComponent::from_edges(self.graph, revised_edges, false, "")
    }
}

pub struct PartialGenePathProcessor<'a> {
    graph: &'a Graph,
    component_finder: MinDistRelevantComponentFinder<'a>,
    naming: &'a Naming<'a>,
}

impl<'a> PartialGenePathProcessor<'a> {
    pub fn new(graph: &'a Graph, naming: &'a Naming<'a>, max_length_coefficient: f64) -> Self {
        Self {
            graph,
            component_finder: MinDistRelevantComponentFinder::new(
                graph,
                naming,
                max_length_coefficient,
            ),
            naming,
        }
    }

    pub fn print_edge_path(&self, path: &EdgePath) -> String {
        let edges: Vec<_> = path
            .sequence()
            .iter()
            .map(|&edge| (self.naming)(self.graph, edge))
            .collect();
        let mut info = format!("[{}]", edges.join(", "));
        write!(
            &mut info,
            ", start: {}, end: {}",
            path.start_pos(),
            path.end_pos()
        )
        .expect("write string");
        info
    }

    pub fn path_seq(&self, path: &EdgePath) -> Sequence {
        path_sequence(self.graph, path)
    }

    pub fn rc_edge_path(&self, path: &EdgePath) -> EdgePath {
        let edges = path.sequence();
        let Some((&first, &last)) = edges.first().zip(edges.last()) else {
            return EdgePath::default();
        };
        EdgePath::new(
            edges
                .iter()
                .rev()
                .map(|&edge| self.graph.conjugate_edge(edge))
                .collect(),
            self.graph.edge_length(last) - path.end_pos(),
            self.graph.edge_length(first) - path.start_pos(),
        )
    }

    pub fn rc_edge_paths(&self, paths: &[EdgePath]) -> Vec<EdgePath> {
        paths.iter().map(|path| self.rc_edge_path(path)).collect()
    }

    fn rc_pos(&self, (edge, offset): GraphPos) -> GraphPos {
        (
            self.graph.conjugate_edge(edge),
            self.graph.edge_length(edge) - offset,
        )
    }

    fn rc_terminates(&self, distances: DistInfo) -> DistInfo {
        distances
            .into_iter()
            .map(|(position, distance)| (self.rc_pos(position), distance))
            .collect()
    }

    pub fn process_partial_gene_path(
        &self,
        gene_path: &EdgePath,
        cds_length_estimate: usize,
        stop_codon_positions: &mut BTreeSet<GraphPos>,
    ) -> GraphComponent<'a> {
        let Some((&first, &last)) = gene_path
            .sequence()
            .first()
            .zip(gene_path.sequence().last())
        else {
            return GraphComponent::new(self.graph, "");
        };
        let backward_offset = self
            .graph
            .edge_length(first)
            .checked_sub(gene_path.start_pos() + 1);
        let Some((forward_offset, backward_offset)) =
            gene_path.end_pos().checked_sub(1).zip(backward_offset)
        else {
            return GraphComponent::new(self.graph, "");
        };

        let forward = CodonFinder::new(self.graph, (last, forward_offset), &STOP_CODONS);
        let ends = forward.terminates(&forward.go());
        stop_codon_positions.extend(ends.keys().copied());
        let backward = CodonFinder::new(
            self.graph,
            (self.graph.conjugate_edge(first), backward_offset),
            &RC_STOP_CODONS,
        );
        let starts = self.rc_terminates(backward.terminates(&backward.go()));
        if starts.is_empty() || ends.is_empty() {
            return GraphComponent::new(self.graph, "");
        }
        self.component_finder.relevant_component(
            cds_length_estimate,
            path_length(self.graph, gene_path),
            &starts,
            &ends,
        )
    }
}

pub struct CdsSubgraphExtractor<'a> {
    graph: &'a Graph,
    mapper: &'a dyn SequenceMapper,
    cds_processor: &'a PartialGenePathProcessor<'a>,
    path_finder: ReadPathFinder<'a>,
}

impl<'a> CdsSubgraphExtractor<'a> {
    pub fn new(
        graph: &'a Graph,
        mapper: &'a dyn SequenceMapper,
        cds_processor: &'a PartialGenePathProcessor<'a>,
    ) -> Self {
        Self {
            graph,
            mapper,
            cds_processor,
            path_finder: ReadPathFinder::new(graph, false, 100),
        }
    }

    fn extract_path(&self, partial_cds: &[u8]) -> io::Result<EdgePath> {
        let read =
            SingleRead::with_name(b"empty_name".to_vec(), partial_cds.to_vec(), (0, 0), true)?;
        let path = self
            .path_finder
            .find_detailed_read_path(&self.mapper.map_read(&read, false));
        if !check_contiguous(self.graph, path.sequence()) {
            eprintln!("Path for partial CDS is not contiguous");
        }
        if path_length(self.graph, &path) + (self.graph.k() as usize)
            < rounded_product(read.size(), 0.7)
        {
            eprintln!("Mapped path is shorter than 70% of the partial CDS");
            Ok(EdgePath::default())
        } else {
            Ok(path)
        }
    }

    pub fn process_partial_cds(
        &self,
        partial_cds: &[u8],
        cds_length_estimate: usize,
        stop_codon_positions: &mut BTreeSet<GraphPos>,
        min_length_to_explore: usize,
        fraction_to_explore: f64,
    ) -> io::Result<GraphComponent<'a>> {
        if partial_cds.len() % 3 != 0 || !(0.0..=1.0).contains(&fraction_to_explore) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "partial CDS length must be divisible by 3 and exploration fraction must be in [0,1]",
            ));
        }
        let crop_length = min_length_to_explore
            .min(partial_cds.len())
            .max(rounded_product(partial_cds.len(), fraction_to_explore))
            / 3
            * 3;
        let mut edges = BTreeSet::new();
        for cds in [
            &partial_cds[partial_cds.len() - crop_length..],
            &partial_cds[..crop_length],
        ] {
            let path = self.extract_path(cds)?;
            let component = self.cds_processor.process_partial_gene_path(
                &path,
                cds_length_estimate,
                stop_codon_positions,
            );
            edges.extend(component.edge_iter());
        }
        Ok(GraphComponent::from_edges(self.graph, edges, false, ""))
    }
}
