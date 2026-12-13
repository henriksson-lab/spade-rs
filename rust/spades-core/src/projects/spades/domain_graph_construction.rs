// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    io,
    path::Path,
    thread,
};

use crate::common::{
    alignment::sequence_mapper_fwd::SequenceMapper,
    assembly_graph::{
        core::graph::{EdgeId, Graph, VertexId},
        dijkstra::dijkstra_helper::{
            create_bounded_dijkstra, create_bounded_dijkstra_with_traceback,
        },
        paths::{
            bidirectional_path::BidirectionalPath,
            mapping_path::MappingPath,
            path_processor::{PathCallback, process_paths},
        },
    },
    configs::pe_config_struct::ScaffolderOptionsT,
    math::xmath,
    modules::path_extend::pe_utils::GraphCoverageMap,
    pipeline::{
        assembly_context::AssemblyContext,
        graph_pack::GraphPack,
        graph_pack_helpers::ensure_index,
        sequence_mapper_gp_api::mapper_instance,
        stage::{AssemblyStage, SavesPolicy},
    },
    sequence::sequence::Sequence,
};

use super::{
    domain_graph::DomainGraph,
    domain_matcher::{ContigAlnInfo, DomainMatcher},
    extract_domains::HmmMatchingConfig,
};

pub struct SetOfForbiddenEdgesPathChooser<'g> {
    graph: &'g Graph,
    forbidden_edges: BTreeSet<Vec<EdgeId>>,
    answer_path: Vec<EdgeId>,
    all_known_answers: Vec<Vec<EdgeId>>,
}

impl<'g> SetOfForbiddenEdgesPathChooser<'g> {
    pub fn new(graph: &'g Graph, forbidden_edges: BTreeSet<Vec<EdgeId>>) -> Self {
        Self {
            graph,
            forbidden_edges,
            answer_path: Vec::new(),
            all_known_answers: Vec::new(),
        }
    }

    fn check_coverage_diff(&self, path: &[EdgeId]) -> bool {
        let mut min_coverage = f64::MAX;
        let mut max_coverage = f64::MIN_POSITIVE;
        for &edge in path {
            let coverage = self.graph.coverage(edge);
            min_coverage = min_coverage.min(coverage);
            max_coverage = max_coverage.max(coverage);
        }
        xmath::ge(50.0, max_coverage / min_coverage)
    }

    fn is_new_path_better(&self, current: &[EdgeId], candidate: &[EdgeId]) -> bool {
        let path_length = |path: &[EdgeId]| {
            path.iter()
                .map(|&edge| self.graph.edge_length(edge))
                .sum::<usize>() as i32
        };
        path_length(candidate) < path_length(current)
    }

    pub fn reset(&mut self) {
        self.answer_path.clear();
        self.all_known_answers.clear();
    }

    pub fn answer(&self) -> &[EdgeId] {
        &self.answer_path
    }

    pub fn all_answers(&self) -> &[Vec<EdgeId>] {
        &self.all_known_answers
    }
}

impl PathCallback for SetOfForbiddenEdgesPathChooser<'_> {
    fn handle_reversed_path(&mut self, reversed_path: &[EdgeId]) {
        let forward: Vec<_> = reversed_path.iter().rev().copied().collect();
        if self.forbidden_edges.iter().any(|forbidden| {
            forbidden
                .first()
                .zip(forbidden.last())
                .is_some_and(|(first, last)| forward.contains(first) && forward.contains(last))
        }) || !self.check_coverage_diff(&forward)
        {
            return;
        }

        if self.answer_path.is_empty() {
            self.all_known_answers.push(forward.clone());
            self.answer_path = forward;
        } else {
            self.all_known_answers.push(self.answer_path.clone());
            if self.is_new_path_better(&self.answer_path, &forward) {
                self.answer_path = forward;
            }
        }
    }
}

type MappingCoordinates = (i32, i32);
type MappingsForPath = BTreeMap<u64, BTreeMap<MappingCoordinates, Vec<VertexId>>>;

pub struct DomainGraphConstructor<'a> {
    pack: &'a GraphPack,
    domain_graph: DomainGraph<'a>,
    set_copynumber: bool,
}

impl<'a> DomainGraphConstructor<'a> {
    pub fn new(pack: &'a GraphPack, set_copynumber: bool) -> Self {
        Self {
            pack,
            domain_graph: DomainGraph::new(&pack.graph),
            set_copynumber,
        }
    }

    pub fn construct_graph(mut self, info: &ContigAlnInfo) -> DomainGraph<'a> {
        eprintln!("Domain graph construction started");
        eprintln!("Constructing nodes...");
        self.construct_nodes(info);
        eprintln!("Constructing strong edges...");
        self.construct_strong_edges();
        eprintln!("Constructing weak edges...");
        self.construct_weak_edges();
        eprintln!(
            "Domain graph constructed, total vertices: {}, edges: {}",
            self.domain_graph.size(),
            self.domain_graph.e_size()
        );
        self.domain_graph
    }

    fn connect_with_weak_edge(
        &mut self,
        first: VertexId,
        second: VertexId,
        chooser: &mut SetOfForbiddenEdgesPathChooser<'_>,
    ) {
        let graph = &self.pack.graph;
        let first_mapping = self.domain_graph.mapping_path(first);
        let last_edge = first_mapping.back().expect("nonempty domain mapping").0;
        let last_mapping = (graph.edge_length(last_edge) - first_mapping.end_pos()) as i32;
        let second_mapping = self.domain_graph.mapping_path(second);
        let first_edge = second_mapping.front().expect("nonempty domain mapping").0;
        let first_mapping = second_mapping.start_pos() as i32;

        let padding = last_mapping + first_mapping;
        if padding > 5000 {
            return;
        }
        let start = graph.edge_end(last_edge);
        let end = graph.edge_start(first_edge);
        if start != end {
            process_paths(
                graph,
                0,
                (4000 - padding) as usize,
                start,
                end,
                chooser,
                usize::MAX,
            );
            if !chooser.answer().is_empty() {
                for connecting in chooser.all_answers() {
                    let length = connecting
                        .iter()
                        .map(|&edge| graph.edge_length(edge))
                        .sum::<usize>();
                    self.domain_graph.add_edge(
                        first,
                        second,
                        false,
                        connecting.clone(),
                        length.wrapping_add(padding as usize),
                    );
                }
            }
        } else {
            self.domain_graph
                .add_edge(first, second, false, Vec::new(), padding as usize);
        }
        chooser.reset();
    }

    fn vertices_reached_from(&self, start_vertex: VertexId) -> HashSet<VertexId> {
        let mut dijkstra = create_bounded_dijkstra(&self.pack.graph, 4000, 10000);
        dijkstra.run(start_vertex);
        dijkstra.reached().map(|(vertex, _)| vertex).collect()
    }

    fn construct_weak_edges(&mut self) {
        let graph = &self.pack.graph;
        let vertices: Vec<_> = self.domain_graph.vertices().collect();
        let forbidden = vertices
            .iter()
            .map(|&vertex| self.domain_graph.domain_edges(vertex).to_vec())
            .collect();
        let mut chooser = SetOfForbiddenEdgesPathChooser::new(graph, forbidden);
        for (index, &first) in vertices.iter().enumerate() {
            if (index + 1).is_multiple_of(100) {
                eprintln!("{} of {} processed.", index + 1, vertices.len());
            }
            if self.domain_graph.has_strong_edge(first) || !self.domain_graph.near_contig_end(first)
            {
                continue;
            }

            let last = *self
                .domain_graph
                .domain_edges(first)
                .last()
                .expect("nonempty domain");
            let reached = self.vertices_reached_from(graph.edge_end(last));
            for &second in &vertices {
                let edge = self.domain_graph.domain_edges(second)[0];
                if reached.contains(&graph.edge_start(edge))
                    && first != second
                    && self.domain_graph.conjugate_vertex(first) != second
                    && self
                        .domain_graph
                        .get_edges_between(first, second)
                        .is_empty()
                    && !self.domain_graph.has_strong_incoming_edge(second)
                    && self.domain_graph.near_contig_start(second)
                {
                    self.connect_with_weak_edge(first, second, &mut chooser);
                }
            }
        }
    }

    fn search_for_subvector(
        scaffold: &BidirectionalPath,
        domain: &MappingPath<EdgeId>,
    ) -> Option<(usize, usize)> {
        let domain = domain.simple_path();
        if domain.is_empty() || domain.len() > scaffold.size() {
            return None;
        }
        let path: Vec<_> = scaffold.iter().collect();
        let index = path
            .windows(domain.len())
            .position(|slice| slice == domain)?;
        Some((index, index + domain.len() - 1))
    }

    fn find_mapping_to_path(
        &self,
        scaffold: &BidirectionalPath,
        domain: &MappingPath<EdgeId>,
    ) -> Option<MappingCoordinates> {
        let (first, last) = Self::search_for_subvector(scaffold, domain)?;
        let graph = &self.pack.graph;
        let length_before = |index: usize| {
            (0..index).fold(0_usize, |length, i| {
                length
                    .wrapping_add(graph.edge_length(scaffold.at(i)))
                    .wrapping_add_signed(scaffold.gap_at(i).gap as isize)
            })
        };
        let start = length_before(first) + domain.start_pos();
        let end = length_before(last) + domain.end_pos();
        Some((start as i32, end as i32))
    }

    fn construct_strong_edges_internal(
        &mut self,
        current: VertexId,
        path: &BidirectionalPath,
        mappings: &mut MappingsForPath,
    ) {
        let Some(coords) = self.find_mapping_to_path(path, self.domain_graph.mapping_path(current))
        else {
            return;
        };
        mappings
            .entry(path.get_id())
            .or_default()
            .entry(coords)
            .or_default()
            .push(current);
        if (coords.1 + 5000) as usize > path.length() {
            self.domain_graph.set_contig_near_end(current);
        }
        if coords.0 < 5000 {
            let reverse = self.domain_graph.conjugate_vertex(current);
            self.domain_graph.set_contig_near_end(reverse);
        }
    }

    fn get_index_from_position(&self, position: usize, path: &BidirectionalPath) -> usize {
        let graph = &self.pack.graph;
        (0..path.size())
            .find(|&index| {
                path.length() - path.length_at(index) + graph.edge_length(path.at(index)) > position
            })
            .unwrap_or(path.size())
    }

    fn find_edges_between_mappings(
        &self,
        first_mapping_end: i32,
        second_mapping_start: i32,
        path: &BidirectionalPath,
    ) -> Vec<EdgeId> {
        if first_mapping_end < 0 || second_mapping_start < 0 {
            return Vec::new();
        }

        let first = self.get_index_from_position(first_mapping_end as usize, path);
        let second = self.get_index_from_position(second_mapping_start as usize, path);
        let graph = &self.pack.graph;
        let mut answer = Vec::new();
        for index in first + 1..second {
            let edge = path.at(index);
            if let Some(&last) = answer.last() {
                let start = graph.edge_end(last);
                let end = graph.edge_start(edge);
                if start != end {
                    let mut dijkstra = create_bounded_dijkstra_with_traceback(graph, 500, 30);
                    dijkstra.run(start);
                    answer.extend(dijkstra.get_shortest_path_to(end));
                }
            }
            answer.push(edge);
        }
        answer
    }

    fn construct_strong_edges(&mut self) {
        let coverage = GraphCoverageMap::from_paths(&self.pack.exspander_paths, false);
        let mut mappings_for_path = MappingsForPath::new();
        let mut from_id_to_path = HashMap::new();
        let vertices: Vec<_> = self.domain_graph.vertices().collect();
        for vertex in vertices {
            let Some((first, _)) = self.domain_graph.mapping_path(vertex).front() else {
                continue;
            };
            for covering in coverage
                .get_covering_paths(first)
                .into_iter()
                .filter_map(|path| path.upgrade())
            {
                self.construct_strong_edges_internal(vertex, &covering, &mut mappings_for_path);
                from_id_to_path.insert(covering.get_id(), covering);
            }
        }

        let mut removed_vertices = BTreeSet::new();
        for (path_id, mappings) in mappings_for_path {
            let path = &from_id_to_path[&path_id];
            if path.is_canonical() {
                continue;
            }

            let mut previous: Option<(MappingCoordinates, VertexId)> = None;
            for (coordinates, current) in mappings.into_iter().flat_map(|(coords, vertices)| {
                vertices.into_iter().map(move |vertex| (coords, vertex))
            }) {
                if removed_vertices.contains(&current) {
                    continue;
                }
                let Some((previous_coords, previous_vertex)) = previous else {
                    previous = Some((coordinates, current));
                    continue;
                };
                if previous_coords.1 > coordinates.0 {
                    removed_vertices.insert(self.domain_graph.conjugate_vertex(current));
                    removed_vertices.insert(current);
                    if self.domain_graph.is_dead_start(current)
                        && self.domain_graph.is_dead_end(current)
                    {
                        self.domain_graph.delete_vertex(current);
                    }
                    continue;
                }

                let distance = coordinates.0 - previous_coords.1;
                if distance > 0
                    && distance < 20_000
                    && !removed_vertices.contains(&previous_vertex)
                    && self
                        .domain_graph
                        .get_edges_between(previous_vertex, current)
                        .is_empty()
                {
                    let edges =
                        self.find_edges_between_mappings(previous_coords.1, coordinates.0, path);
                    self.domain_graph.add_edge(
                        previous_vertex,
                        current,
                        true,
                        edges,
                        distance as usize,
                    );
                }
                previous = Some((coordinates, current));
            }
        }
    }

    fn is_inside_repeat(&self, vertex: VertexId) -> bool {
        let edges = self.domain_graph.domain_edges(vertex);
        if edges.len() > 1 {
            return false;
        }
        let edge = edges[0];
        let graph = &self.pack.graph;
        graph.incoming_edge_count(graph.edge_start(edge)) > 1
            || graph.outgoing_edge_count(graph.edge_end(edge)) > 1
    }

    fn construct_nodes(&mut self, info: &ContigAlnInfo) {
        eprintln!("Reconstructing alignment paths");
        let mapper = mapper_instance(self.pack);
        let mut mappings = vec![MappingPath::new(); info.len()];
        let threads = self.pack.options().nthreads.max(1);
        let chunk_size = info.len().div_ceil(threads).max(1);
        thread::scope(|scope| {
            for (records, output) in info.chunks(chunk_size).zip(mappings.chunks_mut(chunk_size)) {
                let mapper = &mapper;
                scope.spawn(move || {
                    for (alignment, mapping) in records.iter().zip(output) {
                        let sequence = Sequence::from_sequence(alignment.seq.as_slice(), false);
                        *mapping = mapper.map_sequence(&sequence, false);
                    }
                });
            }
        });

        eprintln!("Creating vertices");
        let mut id = 1;
        for (alignment, mapping) in info.iter().zip(mappings) {
            if mapping.empty() {
                continue;
            }
            let start = mapping.start_pos();
            let end = mapping.end_pos();
            self.domain_graph.add_vertex(
                format!("{}_{id}", alignment.name),
                mapping,
                start,
                end,
                alignment.domain_type.clone(),
                alignment.desc.clone(),
            );
            id += 1;
        }
        if self.set_copynumber {
            let vertices: Vec<_> = self.domain_graph.vertices().collect();
            for vertex in vertices {
                let limit = if self.is_inside_repeat(vertex) { 2 } else { 1 };
                self.domain_graph.set_max_visited(vertex, limit);
            }
        }
    }
}

pub struct DomainGraphConstruction {
    config: HmmMatchingConfig,
    scaffolder_options: ScaffolderOptionsT,
}

impl DomainGraphConstruction {
    pub fn new(config: HmmMatchingConfig, scaffolder_options: ScaffolderOptionsT) -> Self {
        Self {
            config,
            scaffolder_options,
        }
    }
}

impl AssemblyStage<AssemblyContext> for DomainGraphConstruction {
    fn name(&self) -> &str {
        "Domain Graph Construction"
    }

    fn id(&self) -> &str {
        "domain_graph_construction"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        let output_dir = &context.launch.output_dir;
        let info = DomainMatcher.match_domains(&context.pack, &self.config.hmm_set, output_dir)?;
        if !info.is_empty() {
            ensure_index(&mut context.pack)?;
        }
        let mut graph = DomainGraphConstructor::new(&context.pack, self.config.set_copynumber)
            .construct_graph(&info);
        graph.find_domain_orderings(
            self.config.component_size_part,
            1,
            self.config.start_only_from_tips,
            self.config.set_copynumber,
            Path::new("gene_clusters.fasta"),
            output_dir,
            &self.scaffolder_options,
        )?;
        graph.export_to_dot(&output_dir.join("domain_graph.dot"))
    }
}
