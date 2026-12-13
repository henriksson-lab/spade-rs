// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{self, BufWriter, Write},
    ops::Deref,
    path::Path,
};

use crate::common::{
    alignment::gap_info::GapDescription,
    assembly_graph::{
        components::graph_component::GraphComponent,
        core::{
            graph::{EdgeId, Graph, VertexId},
            graph_core::DataMaster,
            observable_graph::ObservableGraph,
        },
        paths::{
            bidirectional_path::{BidirectionalPath, Gap, Trash},
            bidirectional_path_container::PathContainer,
            bidirectional_path_io::{
                bidirectional_path_output::{GfaPathWriter, PathWriter, Version},
                io_support::ScaffoldSequenceMaker,
            },
            mapping_path::{MappingPath, MappingRange},
        },
    },
    configs::pe_config_struct::ScaffolderOptionsT,
    io::reads::osequencestream::OSequenceStreamBgc,
    math::xmath,
    modules::path_extend::gap_analyzer::{GapAnalyzer, LaGapAnalyzer},
};

const PACKAGE_VERSION: &str = include_str!("../../../../../spades/VERSION");

#[derive(Clone)]
pub struct DomainVertexData {
    mapping_path: MappingPath<EdgeId>,
    domain_name: String,
    domain_desc: String,
    start_coord: usize,
    end_coord: usize,
    max_visited: usize,
    current_visited: usize,
    visited: bool,
    was_started: bool,
    near_contig_end: bool,
    near_contig_start: bool,
}

impl Default for DomainVertexData {
    fn default() -> Self {
        Self::new(MappingPath::new(), "None".to_owned(), String::new(), 0, 0)
    }
}

impl DomainVertexData {
    pub fn new(
        mapping_path: MappingPath<EdgeId>,
        domain_name: String,
        domain_desc: String,
        start_coord: usize,
        end_coord: usize,
    ) -> Self {
        Self {
            mapping_path,
            domain_name,
            domain_desc,
            start_coord,
            end_coord,
            max_visited: 1,
            current_visited: 0,
            visited: false,
            was_started: false,
            near_contig_end: false,
            near_contig_start: false,
        }
    }

    pub fn domain_edges(&self) -> &[EdgeId] {
        self.mapping_path.simple_path()
    }

    pub fn mapping_path(&self) -> &MappingPath<EdgeId> {
        &self.mapping_path
    }

    fn conjugate_range(range: MappingRange, length: usize) -> MappingRange {
        MappingRange::from_positions(
            range.initial_range.start_pos,
            range.initial_range.end_pos,
            length - range.mapped_range.end_pos,
            length - range.mapped_range.start_pos,
        )
    }

    pub fn conjugate(&self, graph: &Graph) -> Self {
        let mut conjugate = self.clone();
        if self.mapping_path.empty() {
            return conjugate;
        }
        conjugate.mapping_path =
            MappingPath::from_pairs(self.mapping_path.iter().rev().map(|(edge, range)| {
                let reversed = graph.conjugate_edge(edge);
                (
                    reversed,
                    Self::conjugate_range(range, graph.edge_length(reversed)),
                )
            }));
        let reversed_start = conjugate.mapping_path.edge_at(0);
        let reversed_end = conjugate
            .mapping_path
            .edge_at(conjugate.mapping_path.size() - 1);
        conjugate.start_coord = graph.edge_length(reversed_start) - self.end_coord;
        conjugate.end_coord = graph.edge_length(reversed_end) - self.start_coord;
        conjugate.near_contig_end = self.near_contig_start;
        conjugate.near_contig_start = self.near_contig_end;
        conjugate
    }

    pub fn length(&self, graph: &Graph) -> usize {
        let length: usize = self
            .domain_edges()
            .iter()
            .map(|&edge| graph.edge_length(edge))
            .sum();
        length
            .wrapping_sub(self.start_coord)
            .wrapping_sub(self.end_coord)
    }
}

#[derive(Clone)]
pub struct DomainEdgeData {
    strong: bool,
    edges: Vec<EdgeId>,
    length: usize,
}

impl DomainEdgeData {
    pub fn new(strong: bool, edges: Vec<EdgeId>, length: usize) -> Self {
        Self {
            strong,
            edges,
            length,
        }
    }

    pub fn strong(&self) -> bool {
        self.strong
    }

    pub fn debruijn_edges(&self) -> &[EdgeId] {
        &self.edges
    }

    pub fn length(&self) -> usize {
        self.length
    }

    pub fn conjugate(&self, graph: &Graph) -> Self {
        Self::new(
            self.strong,
            self.edges
                .iter()
                .rev()
                .map(|&edge| graph.conjugate_edge(edge))
                .collect(),
            self.length,
        )
    }
}

pub struct DomainGraphDataMaster<'g>(&'g Graph);

impl DataMaster for DomainGraphDataMaster<'_> {
    type VertexData = DomainVertexData;
    type EdgeData = DomainEdgeData;

    fn conjugate_vertex(&self, data: &DomainVertexData) -> DomainVertexData {
        data.conjugate(self.0)
    }

    fn conjugate_edge(&self, data: &DomainEdgeData) -> DomainEdgeData {
        data.conjugate(self.0)
    }

    fn is_self_conjugate(&self, _: &DomainEdgeData) -> bool {
        false
    }

    fn vertex_length(&self, data: &DomainVertexData) -> usize {
        data.length(self.0)
    }

    fn edge_length(&self, data: &DomainEdgeData) -> usize {
        data.length()
    }
}

#[derive(Default)]
pub struct Arrangements {
    pub component_size: usize,
    pub strong_edges: usize,
    pub weak_edges: usize,
    pub arrangements: Vec<Vec<VertexId>>,
}

impl Arrangements {
    pub fn is_empty(&self) -> bool {
        self.component_size == 0
    }
}

pub struct DomainGraph<'g> {
    graph: ObservableGraph<DomainGraphDataMaster<'g>>,
    assembly_graph: &'g Graph,
    vertex_names: BTreeMap<VertexId, String>,
    contig_paths: PathContainer,
}

impl<'g> Deref for DomainGraph<'g> {
    type Target = ObservableGraph<DomainGraphDataMaster<'g>>;

    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}

impl<'g> DomainGraph<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self {
            graph: ObservableGraph::new(DomainGraphDataMaster(graph)),
            assembly_graph: graph,
            vertex_names: BTreeMap::new(),
            contig_paths: PathContainer::new(),
        }
    }

    pub fn add_vertex(
        &mut self,
        name: String,
        mapping_path: MappingPath<EdgeId>,
        start_coord: usize,
        end_coord: usize,
        domain_name: String,
        domain_desc: String,
    ) -> VertexId {
        let data = DomainVertexData::new(
            mapping_path,
            domain_name,
            domain_desc,
            start_coord,
            end_coord,
        );
        let vertex = self.graph.add_vertex(data, VertexId::NONE, VertexId::NONE);
        let reverse = self.conjugate_vertex(vertex);
        self.vertex_names.insert(reverse, format!("{name}_rc"));
        self.vertex_names.insert(vertex, name);
        vertex
    }

    pub fn delete_vertex(&mut self, vertex: VertexId) {
        let conjugate = self.conjugate_vertex(vertex);
        self.graph.delete_vertex(vertex);
        self.vertex_names.remove(&vertex);
        self.vertex_names.remove(&conjugate);
    }

    pub fn add_edge(
        &mut self,
        from: VertexId,
        to: VertexId,
        strong: bool,
        edges: Vec<EdgeId>,
        length: usize,
    ) -> EdgeId {
        let data = DomainEdgeData::new(strong, edges, length);
        self.graph
            .add_edge(from, to, data, EdgeId::NONE, EdgeId::NONE)
    }

    pub fn get_vertex_name(&self, vertex: VertexId) -> &str {
        &self.vertex_names[&vertex]
    }

    pub fn get_domain_name(&self, vertex: VertexId) -> &str {
        &self.vertex_data(vertex).domain_name
    }

    pub fn get_domain_desc(&self, vertex: VertexId) -> &str {
        &self.vertex_data(vertex).domain_desc
    }

    pub fn domain_edges(&self, vertex: VertexId) -> &[EdgeId] {
        self.vertex_data(vertex).domain_edges()
    }

    pub fn mapping_path(&self, vertex: VertexId) -> &MappingPath<EdgeId> {
        self.vertex_data(vertex).mapping_path()
    }

    fn set_visited(&mut self, vertex: VertexId) {
        let conjugate = self.conjugate_vertex(vertex);
        self.graph.core_mut().vertex_data_mut(vertex).visited = true;
        self.graph.core_mut().vertex_data_mut(conjugate).visited = true;
    }

    fn set_was_started(&mut self, vertex: VertexId) {
        let conjugate = self.conjugate_vertex(vertex);
        self.graph.core_mut().vertex_data_mut(vertex).was_started = true;
        self.graph.core_mut().vertex_data_mut(conjugate).was_started = true;
    }

    pub fn set_max_visited(&mut self, vertex: VertexId, value: usize) {
        self.graph.core_mut().vertex_data_mut(vertex).max_visited = value;
    }

    pub fn get_max_visited(&self, vertex: VertexId) -> usize {
        self.vertex_data(vertex).max_visited
    }

    pub fn get_current_visited(&self, vertex: VertexId) -> usize {
        self.vertex_data(vertex).current_visited
    }

    fn get_start_coord(&self, vertex: VertexId) -> usize {
        self.vertex_data(vertex).start_coord
    }

    fn get_end_coord(&self, vertex: VertexId) -> usize {
        self.vertex_data(vertex).end_coord
    }

    fn debruijn_edges(&self, edge: EdgeId) -> &[EdgeId] {
        self.edge_data(edge).debruijn_edges()
    }

    fn increment_visited(&mut self, vertex: VertexId) {
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .current_visited += 1;
    }

    fn decrement_visited(&mut self, vertex: VertexId) {
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .current_visited -= 1;
    }

    pub fn strong(&self, edge: EdgeId) -> bool {
        self.edge_data(edge).strong()
    }

    pub fn has_strong_edge(&self, vertex: VertexId) -> bool {
        self.outgoing_edges(vertex).any(|edge| self.strong(edge))
    }

    pub fn strong_edge_count(&self, vertex: VertexId) -> usize {
        self.outgoing_edges(vertex)
            .filter(|&edge| self.strong(edge))
            .count()
    }

    pub fn weak_edge_count(&self, vertex: VertexId) -> usize {
        self.outgoing_edges(vertex)
            .filter(|&edge| !self.strong(edge))
            .count()
    }

    pub fn has_strong_incoming_edge(&self, vertex: VertexId) -> bool {
        self.incoming_edges(vertex).any(|edge| self.strong(edge))
    }

    pub fn near_contig_start(&self, vertex: VertexId) -> bool {
        self.vertex_data(vertex).near_contig_start
    }

    pub fn near_contig_end(&self, vertex: VertexId) -> bool {
        self.vertex_data(vertex).near_contig_end
    }

    pub fn visited(&self, vertex: VertexId) -> bool {
        self.vertex_data(vertex).visited
    }

    pub fn was_started(&self, vertex: VertexId) -> bool {
        self.vertex_data(vertex).was_started
    }

    pub fn set_contig_near_end(&mut self, vertex: VertexId) {
        let conjugate = self.conjugate_vertex(vertex);
        self.graph
            .core_mut()
            .vertex_data_mut(vertex)
            .near_contig_end = true;
        self.graph
            .core_mut()
            .vertex_data_mut(conjugate)
            .near_contig_start = true;
    }

    fn output_stat(result: &Arrangements, writer: &mut impl Write) -> io::Result<()> {
        writeln!(
            writer,
            "# domains in the component - {}",
            result.component_size
        )?;
        writeln!(
            writer,
            "# Strong/weak edges in the component - {}/{}",
            result.strong_edges, result.weak_edges
        )
    }

    fn coverage_copy_number(&self, vertex: VertexId, base_coverage: f64) -> usize {
        let minimum_coverage = self
            .domain_edges(vertex)
            .iter()
            .map(|&edge| self.assembly_graph.coverage(edge))
            .fold(f64::MAX, f64::min);
        let ratio = minimum_coverage / base_coverage;
        if ratio.is_finite() {
            ratio.round() as usize
        } else {
            0
        }
    }

    fn set_copynumber(&mut self, preliminary: &BTreeSet<VertexId>) {
        let graph = self.assembly_graph;
        let base_coverage = preliminary
            .iter()
            .flat_map(|&vertex| self.domain_edges(vertex))
            .copied()
            .filter(|&edge| graph.edge_length(edge) > 500)
            .map(|edge| graph.coverage(edge))
            .fold(f64::MAX, f64::min);
        if xmath::eq(base_coverage, f64::MAX) {
            return;
        }

        for &vertex in preliminary {
            let count = self.coverage_copy_number(vertex, base_coverage).max(1);
            self.set_max_visited(vertex, count);
        }
    }

    fn output_stat_arrangement(
        &self,
        candidate: &[VertexId],
        id: usize,
        writer: &mut impl Write,
    ) -> io::Result<()> {
        writeln!(writer, "BGC candidate {id}")?;
        let mut nrps = false;
        let mut pks = false;
        for (index, &vertex) in candidate.iter().enumerate() {
            if index != 0 {
                write!(writer, "-")?;
            }
            let name = match self.get_domain_name(vertex) {
                "AMP" => {
                    nrps = true;
                    "A"
                }
                "CStart" => {
                    nrps = true;
                    "C"
                }
                name @ ("AT" | "KR" | "KS") => {
                    pks = true;
                    name
                }
                name => name,
            };
            write!(writer, "{name}")?;
        }
        let kind = match (nrps, pks) {
            (true, true) => "NRPS/PKS",
            (true, false) => "NRPS",
            (false, true) => "PKS",
            (false, false) => "Custom",
        };
        writeln!(writer, "\nPredicted type: {kind}\nDomain coordinates:")?;
        let graph = self.assembly_graph;
        let mut current_coord = 0_usize;
        let mut previous = None;
        let append =
            |edges: &[EdgeId], previous: &mut Option<EdgeId>, current_coord: &mut usize| {
                for &edge in edges {
                    if *previous == Some(edge) {
                        continue;
                    }
                    let gap = if previous
                        .is_some_and(|prev| graph.edge_end(prev) != graph.edge_start(edge))
                    {
                        100
                    } else {
                        0
                    };
                    *current_coord += graph.edge_length(edge) + gap;
                    *previous = Some(edge);
                }
            };
        for (index, &vertex) in candidate.iter().enumerate() {
            let domain = self.domain_edges(vertex);
            append(domain, &mut previous, &mut current_coord);
            let sum: usize = domain.iter().map(|&edge| graph.edge_length(edge)).sum();
            let start = (self.get_start_coord(vertex) + current_coord).wrapping_sub(sum);
            let end = self.get_end_coord(vertex) + current_coord
                - graph.edge_length(previous.expect("nonempty mapped domain"));
            writeln!(writer, "{start} {end}")?;
            if let Some(&next) = candidate.get(index + 1)
                && let Some(&edge) = self.get_edges_between(vertex, next).first()
            {
                append(self.debruijn_edges(edge), &mut previous, &mut current_coord);
            }
        }
        Ok(())
    }

    fn find_basic_statistic(&self, writer: &mut impl Write) -> io::Result<()> {
        let mut domains = BTreeMap::new();
        let mut domain_counts = BTreeMap::<_, usize>::new();
        for vertex in self.vertices() {
            let name = self.get_domain_name(vertex);
            domains.insert(name, self.get_domain_desc(vertex));
            *domain_counts.entry(name).or_default() += 1;
        }
        for (name, description) in domains {
            writeln!(writer, "{name} - {description}")?;
        }
        for (name, count) in domain_counts {
            writeln!(writer, "# {name}-domains - {count}")?;
        }
        writeln!(writer)
    }

    fn prelim_dfs(&self, vertex: VertexId, preliminary: &mut BTreeSet<VertexId>) {
        let mut next = vec![vertex];
        while let Some(vertex) = next.pop() {
            for edge in self.outgoing_edges(vertex) {
                let to = self.edge_end(edge);
                if preliminary.insert(to) {
                    next.push(to);
                }
            }
        }
    }

    pub fn convert_gap_description(&self, gap: &GapDescription) -> Gap {
        if *gap == GapDescription::default() {
            return Gap::invalid();
        }
        Gap::with_details(
            gap.estimated_dist() + self.assembly_graph.k() as i32
                - gap.left_trim() as i32
                - gap.right_trim() as i32,
            Trash {
                previous: gap.left_trim() as u32,
                current: gap.right_trim() as u32,
            },
            false,
            None,
        )
    }

    fn path_to_sequence(
        &self,
        path: &BidirectionalPath,
        answer: &[VertexId],
        options: &ScaffolderOptionsT,
    ) {
        let graph = self.assembly_graph;
        let analyzer = LaGapAnalyzer::new(
            graph,
            options.min_overlap_length,
            options.flank_multiplication_coefficient,
            options.flank_addition_coefficient,
        );
        let append = |edges: &[EdgeId], check_dead_ends: bool| {
            for &edge in edges {
                if !path.is_empty() && path.back() == edge {
                    continue;
                }

                let mut gap = Gap::default();
                if !path.is_empty() {
                    let end = graph.edge_end(path.back());
                    let start = graph.edge_start(edge);
                    if end != start
                        && (!check_dead_ends
                            || (graph.is_dead_end(end) && graph.is_dead_start(start)))
                    {
                        let description =
                            GapDescription::new(path.back(), edge, -(graph.k() as i32), 0, 0);
                        analyzer.fix_gap(&description);
                        // The native domain graph converts the original estimate.
                        gap = self.convert_gap_description(&description);
                    }
                }
                path.push_back(graph, edge, gap);
            }
        };

        for (index, &vertex) in answer.iter().enumerate() {
            append(self.domain_edges(vertex), true);
            if let Some(&next) = answer.get(index + 1)
                && let Some(&edge) = self.get_edges_between(vertex, next).first()
            {
                append(self.debruijn_edges(edge), false);
            }
        }
    }

    fn find_all_possible_arrangements(
        &mut self,
        vertex: VertexId,
        component_size_part: usize,
        component_min_size: usize,
        set_copynumber: bool,
    ) -> Arrangements {
        let mut preliminary = BTreeSet::from([vertex]);
        self.prelim_dfs(vertex, &mut preliminary);
        let component_size = preliminary.len();
        if component_size < component_min_size {
            return Arrangements::default();
        }

        let mut result = Arrangements {
            component_size,
            strong_edges: preliminary
                .iter()
                .map(|&vertex| self.strong_edge_count(vertex))
                .sum(),
            weak_edges: preliminary
                .iter()
                .map(|&vertex| self.weak_edge_count(vertex))
                .sum(),
            arrangements: Vec::new(),
        };
        if set_copynumber {
            self.set_copynumber(&preliminary);
        }
        for vertex in preliminary {
            self.set_visited(vertex);
        }
        self.final_dfs(
            vertex,
            &mut result.arrangements,
            component_size / component_size_part,
        );
        result
    }

    fn final_dfs(
        &mut self,
        vertex: VertexId,
        answer: &mut Vec<Vec<VertexId>>,
        accepted_size: usize,
    ) {
        struct Frame {
            vertex: VertexId,
            next_edge: usize,
            strong_only: bool,
            extended: bool,
        }

        impl Frame {
            fn new(graph: &DomainGraph<'_>, vertex: VertexId) -> Self {
                Self {
                    vertex,
                    next_edge: 0,
                    strong_only: graph.has_strong_edge(vertex),
                    extended: false,
                }
            }
        }

        let mut stack = vec![Frame::new(self, vertex)];
        let mut path = vec![vertex];
        self.increment_visited(vertex);
        let mut iteration = 1;
        while let Some(frame) = stack.last_mut() {
            if answer.len() > 50 || iteration > 10_000_000 {
                break;
            }
            if let Some(edge) = self.outgoing_edges(frame.vertex).nth(frame.next_edge) {
                frame.next_edge += 1;
                let next = self.edge_end(edge);
                let admissible = if frame.strong_only {
                    self.strong(edge)
                } else {
                    self.get_current_visited(next) < self.get_max_visited(next)
                };
                if admissible {
                    frame.extended = true;
                    self.increment_visited(next);
                    stack.push(Frame::new(self, next));
                    path.push(next);
                    iteration += 1;
                }
            } else {
                if path.len() >= accepted_size
                    && !frame.extended
                    && (path.len() == 1 || !self.was_started(frame.vertex))
                {
                    answer.push(path.clone());
                }
                self.decrement_visited(frame.vertex);
                stack.pop();
                path.pop();
            }
        }
        for frame in stack {
            self.decrement_visited(frame.vertex);
        }
    }

    fn collect_edges(path: &BidirectionalPath) -> BTreeSet<EdgeId> {
        path.iter().collect()
    }

    fn output_component(
        &self,
        path: &BidirectionalPath,
        component_id: usize,
        ordering_id: usize,
        output_dir: &Path,
    ) -> io::Result<()> {
        let graph = self.assembly_graph;
        let component = GraphComponent::from_edges(graph, Self::collect_edges(path), true, "");
        let path = output_dir
            .join("bgc_in_gfa")
            .join(format!("{component_id}_{ordering_id}.gfa"));
        let mut stream = BufWriter::new(File::create(path)?);
        GfaPathWriter::new(graph, &mut stream, Version::GfaV12)
            .write_segments_and_links_component(&component, "SPAdes", PACKAGE_VERSION.trim())?;
        stream.flush()
    }

    pub fn export_to_dot(&self, output_path: &Path) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(output_path)?);
        writeln!(writer, "digraph domain_graph {{")?;
        for vertex in self.vertices() {
            let name = self.get_vertex_name(vertex);
            writeln!(
                writer,
                "\"{name}\" [label=\"{} {name} {}\"];",
                self.get_domain_name(vertex),
                self.get_max_visited(vertex),
            )?;
        }
        for edge in self.edges() {
            let style = if self.strong(edge) { "bold" } else { "dotted" };
            writeln!(
                writer,
                "\"{}\" -> \"{}\" [label={} style={style}];",
                self.get_vertex_name(self.edge_start(edge)),
                self.get_vertex_name(self.edge_end(edge)),
                self.edge_length(edge),
            )?;
        }
        write!(writer, "}}")?;
        writer.flush()
    }

    pub fn find_domain_orderings(
        &mut self,
        component_size_part: usize,
        component_min_size: usize,
        start_only_from_tips: bool,
        set_copynumber: bool,
        output_filename: &Path,
        output_dir: &Path,
        options: &ScaffolderOptionsT,
    ) -> io::Result<()> {
        if component_size_part == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "component_size_part must be positive",
            ));
        }
        fs::create_dir_all(output_dir.join("bgc_in_gfa"))?;
        let mut statistics = BufWriter::new(File::create(output_dir.join("hmm_statistics.txt"))?);
        self.find_basic_statistic(&mut statistics)?;

        let start: Vec<_> = self
            .vertices()
            .filter(|&v| self.is_dead_start(v) && (component_min_size <= 1 || self.is_dead_end(v)))
            .collect();
        let additional: Vec<_> = if start_only_from_tips {
            Vec::new()
        } else {
            self.vertices()
                .filter(|&v| !self.has_strong_incoming_edge(v) && self.incoming_edge_count(v) != 0)
                .collect()
        };
        eprintln!("Total start vertices: {}", start.len());

        let mut answer = Vec::new();
        for vertex in start {
            if self.was_started(vertex) {
                continue;
            }
            let result = self.find_all_possible_arrangements(
                vertex,
                component_size_part,
                component_min_size,
                set_copynumber,
            );
            self.set_was_started(vertex);
            if !result.is_empty() {
                answer.push(result);
            }
        }
        for vertex in additional {
            if self.visited(vertex) {
                continue;
            }
            let result = self.find_all_possible_arrangements(
                vertex,
                component_size_part,
                component_min_size,
                set_copynumber,
            );
            if !result.is_empty() {
                answer.push(result);
            }
        }
        answer.sort_by_key(|result| Reverse(result.component_size));

        let graph = self.assembly_graph;
        let path_writer = PathWriter::new(graph);
        let seq_maker = ScaffoldSequenceMaker::new(graph);
        let mut output = OSequenceStreamBgc::new(output_dir.join(output_filename))?;
        for (index, entry) in answer.into_iter().enumerate() {
            let component_id = index + 1;
            writeln!(statistics, "BGC subgraph {component_id}")?;
            Self::output_stat(&entry, &mut statistics)?;
            for (index, arrangement) in entry.arrangements.into_iter().enumerate() {
                let ordering_id = index + 1;
                self.output_stat_arrangement(&arrangement, ordering_id, &mut statistics)?;
                let path = BidirectionalPath::new();
                self.path_to_sequence(&path, &arrangement, options);
                let topology = if path.is_circular(graph) {
                    "circular"
                } else {
                    "linear"
                };
                writeln!(
                    statistics,
                    "Edge order: \n{}\nPath is {topology}",
                    path_writer.to_path_string(&path)
                )?;
                self.output_component(&path, component_id, ordering_id, output_dir)?;
                output.set_cluster(component_id, ordering_id, arrangement.len());
                output.write(&seq_maker.make_sequence(&path))?;
                self.contig_paths.create_pair(graph, path);
            }
        }
        statistics.flush()?;
        output.close()
    }
}
