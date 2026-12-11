// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::{
    assembly_graph::core::graph::{EdgeId, Graph, VertexId},
    auxiliary_graphs::{
        contracted_graph::contracted_graph::ContractedGraph,
        scaffold_graph::scaffold_vertex::ScaffoldVertex,
    },
    io::utils::id_mapper::IdMapper,
    math::xmath,
};

pub type LinkMap = BTreeMap<EdgeId, BTreeSet<EdgeId>>;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum VertexState {
    Completely,
    Partially,
    Ambiguous,
    Uncovered,
}

pub struct VertexResult {
    pub state: VertexState,
    pub total_score: usize,
    pub supporting_score: usize,
    pub supported_pairs: BTreeMap<EdgeId, EdgeId>,
}

#[derive(Default)]
pub struct VertexResults {
    pub vertex_to_result: BTreeMap<VertexId, VertexResult>,
}

pub trait ResolutionGraph {
    fn vertices(&self) -> impl Iterator<Item = VertexId>;
    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId;
    fn incoming_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId>;
    fn outgoing_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId>;
    fn incoming_edge_count(&self, vertex: VertexId) -> usize;
    fn outgoing_edge_count(&self, vertex: VertexId) -> usize;
}

impl ResolutionGraph for Graph {
    fn vertices(&self) -> impl Iterator<Item = VertexId> {
        self.view().core().vertices()
    }

    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        self.view().core().conjugate_vertex(vertex)
    }

    fn incoming_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> {
        self.view().core().incoming_edges(vertex)
    }

    fn outgoing_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> {
        self.view().core().outgoing_edges(vertex)
    }

    fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.view().core().incoming_edge_count(vertex)
    }

    fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.view().core().outgoing_edge_count(vertex)
    }
}

impl ResolutionGraph for ContractedGraph<'_> {
    fn vertices(&self) -> impl Iterator<Item = VertexId> {
        self.vertices()
    }

    fn conjugate_vertex(&self, vertex: VertexId) -> VertexId {
        self.conjugate_vertex(vertex)
    }

    fn incoming_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> {
        self.incoming_edges(vertex)
            .map(ScaffoldVertex::get_first_edge)
    }

    fn outgoing_edges(&self, vertex: VertexId) -> impl Iterator<Item = EdgeId> {
        self.outgoing_edges(vertex)
            .map(ScaffoldVertex::get_first_edge)
    }

    fn incoming_edge_count(&self, vertex: VertexId) -> usize {
        self.incoming_edge_count(vertex)
    }

    fn outgoing_edge_count(&self, vertex: VertexId) -> usize {
        self.outgoing_edge_count(vertex)
    }
}

pub struct VertexResolver<'a, G> {
    graph: &'a G,
    assembly_graph: &'a Graph,
    links: &'a LinkMap,
    score_threshold: f64,
    rel_threshold: f64,
}

impl<'a, G: ResolutionGraph> VertexResolver<'a, G> {
    pub fn new(
        graph: &'a G,
        assembly_graph: &'a Graph,
        links: &'a LinkMap,
        score_threshold: f64,
        rel_threshold: f64,
    ) -> Self {
        Self {
            graph,
            assembly_graph,
            links,
            score_threshold,
            rel_threshold,
        }
    }

    pub fn resolve_vertices(
        &self,
        score_function: impl Fn(EdgeId, EdgeId) -> f64,
    ) -> VertexResults {
        let mut vertices = Vec::new();
        let mut total_in = 0;
        let mut total_out = 0;
        for vertex in self.graph.vertices() {
            if vertex > self.graph.conjugate_vertex(vertex) {
                continue;
            }

            let incoming = self.graph.incoming_edge_count(vertex);
            let outgoing = self.graph.outgoing_edge_count(vertex);
            if incoming >= 2 && outgoing >= 2 {
                vertices.push(vertex);
                total_in += incoming;
                total_out += outgoing;
            }
        }
        eprintln!("{} complex vertices", vertices.len());
        eprintln!("Total indegree: {total_in}, total outdegree: {total_out}");

        VertexResults {
            vertex_to_result: vertices
                .into_iter()
                .map(|vertex| (vertex, self.resolve_vertex(vertex, &score_function)))
                .collect(),
        }
    }

    pub fn resolve_vertex(
        &self,
        vertex: VertexId,
        score_function: &impl Fn(EdgeId, EdgeId) -> f64,
    ) -> VertexResult {
        const TRUSTED_LINK_BONUS: f64 = 1_000_000.0;
        let mut total_score = 0;
        let mut supporting_score = 0;
        let mut in_to_out = BTreeMap::new();
        let mut is_ambiguous = false;
        let mut is_covered = false;

        for incoming in self.graph.incoming_edges(vertex) {
            let mut max_pair = (EdgeId::NONE, EdgeId::NONE);
            let mut max_score = 0;
            let mut contender_score = 0;
            for outgoing in self.graph.outgoing_edges(vertex) {
                if incoming == outgoing || incoming == self.assembly_graph.conjugate_edge(outgoing)
                {
                    continue;
                }

                let mut score = score_function(incoming, outgoing);
                if self
                    .links
                    .get(&incoming)
                    .is_some_and(|links| links.contains(&outgoing))
                {
                    score += TRUSTED_LINK_BONUS;
                }
                total_score += score as usize;
                if xmath::ge(score, self.score_threshold) {
                    is_covered = true;
                    if score > max_score as f64 {
                        contender_score = max_score;
                        max_score = score as usize;
                        max_pair = (incoming, outgoing);
                    }
                }
            }

            if (max_score as f64) < contender_score as f64 * self.rel_threshold {
                is_ambiguous = true;
            } else if (max_score as f64) >= self.score_threshold {
                in_to_out.insert(max_pair.0, max_pair.1);
                supporting_score += max_score;
            }
        }
        let state = self.get_state(&mut in_to_out, vertex, is_ambiguous, is_covered);
        VertexResult {
            state,
            total_score,
            supporting_score,
            supported_pairs: in_to_out,
        }
    }

    fn get_state(
        &self,
        in_to_out: &mut BTreeMap<EdgeId, EdgeId>,
        vertex: VertexId,
        is_ambiguous: bool,
        is_covered: bool,
    ) -> VertexState {
        let out_edges: BTreeSet<_> = in_to_out.values().copied().collect();
        if is_ambiguous || in_to_out.len() > out_edges.len() {
            let mut indegree = BTreeMap::new();
            for outgoing in in_to_out.values() {
                *indegree.entry(*outgoing).or_insert(0usize) += 1;
            }
            let unique: BTreeMap<_, _> = in_to_out
                .iter()
                .filter(|&(_, outgoing)| indegree[outgoing] == 1)
                .map(|(&incoming, &outgoing)| (incoming, outgoing))
                .collect();
            if unique.is_empty() {
                return VertexState::Ambiguous;
            }
            *in_to_out = unique;
            return VertexState::Partially;
        }
        if !is_covered {
            VertexState::Uncovered
        } else if in_to_out.len() == self.graph.incoming_edge_count(vertex) {
            VertexState::Completely
        } else {
            VertexState::Partially
        }
    }

    pub fn print_vertex_results(
        &self,
        results: &VertexResults,
        output_path: &Path,
        names: &IdMapper<String>,
    ) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(output_path)?);
        writeln!(
            writer,
            "Vertex Id\tInDegree\tInEdges\tOutDegree\tOutEdges\tVertex result\tSupported paths\tTotal links\tAnswer links\tAnswer"
        )?;
        let mut counts = [0usize; 4];
        for (&vertex, result) in &results.vertex_to_result {
            counts[result.state as usize] += 1;
            writeln!(
                writer,
                "{}",
                self.vertex_result_string(vertex, result, names)
            )?;
        }
        eprintln!(
            "{} uncovered vertices",
            counts[VertexState::Uncovered as usize]
        );
        eprintln!(
            "{} ambiguous vertices",
            counts[VertexState::Ambiguous as usize]
        );
        eprintln!(
            "{} partially resolved vertices",
            counts[VertexState::Partially as usize]
        );
        eprintln!(
            "{} completely resolved vertices",
            counts[VertexState::Completely as usize]
        );
        writer.flush()
    }

    pub fn vertex_result_string(
        &self,
        vertex: VertexId,
        result: &VertexResult,
        names: &IdMapper<String>,
    ) -> String {
        let name = |edge: EdgeId| names[edge.int_id() as usize].as_str();
        let answer = result
            .supported_pairs
            .iter()
            .map(|(&first, &second)| format!("{}#{}", name(first), name(second)))
            .collect::<Vec<_>>()
            .join(",");
        let incoming = self
            .graph
            .incoming_edges(vertex)
            .map(name)
            .collect::<Vec<_>>()
            .join(",");
        let outgoing = self
            .graph
            .outgoing_edges(vertex)
            .map(name)
            .collect::<Vec<_>>()
            .join(",");
        format!(
            "{}\t{}\t{incoming}\t{}\t{outgoing}\t{:?}\t{}\t{}\t{}\t{answer}",
            vertex.int_id(),
            self.graph.incoming_edge_count(vertex),
            self.graph.outgoing_edge_count(vertex),
            result.state,
            result.supported_pairs.len(),
            result.total_score,
            result.supporting_score,
        )
    }
}
