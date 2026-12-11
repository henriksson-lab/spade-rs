// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::common::assembly_graph::components::connected_component::ConnectedComponentCounter;
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::paths::bidirectional_path::{
    BidirectionalPath, Gap, PathGraph, ends_with_interstrand_bulge,
};
use crate::common::assembly_graph::paths::bidirectional_path_container::PathContainer;
use crate::common::io::reads::header_naming::{
    DEFAULT_CONTIG_PREFIX, add_component_id, make_contig_id_with_coverage, make_rna_contig_id,
};

pub struct ScaffoldInfo<'p> {
    pub sequence: Vec<u8>,
    pub path: &'p BidirectionalPath,
    pub name: String,
}

impl<'p> ScaffoldInfo<'p> {
    pub fn new(sequence: Vec<u8>, path: &'p BidirectionalPath) -> Self {
        Self {
            sequence,
            path,
            name: String::new(),
        }
    }

    pub fn length(&self) -> usize {
        self.sequence.len()
    }

    pub fn coverage(&self, graph: &PathGraph) -> f64 {
        self.path.coverage(graph)
    }
}

pub type ScaffoldStorage<'p> = Vec<ScaffoldInfo<'p>>;

pub struct ScaffoldSequenceMaker<'g> {
    graph: &'g Graph,
    k: usize,
}

impl<'g> ScaffoldSequenceMaker<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self {
            graph,
            k: graph.k() as usize,
        }
    }

    pub fn make_sequence(&self, path: &BidirectionalPath) -> Vec<u8> {
        let graph = self.graph;
        let simple = path.simple_path();
        if simple.size() == 1 && ends_with_interstrand_bulge(graph, path) {
            let edge = simple.back();
            return graph
                .edge_nucls(edge)
                .subseq(self.k, graph.edge_length(edge))
                .str()
                .into_bytes();
        }
        if simple.is_empty() {
            return Vec::new();
        }
        let first = simple.front();
        let first_overlap = graph.vertex_data(graph.edge_start(first)).overlap() as usize;
        let mut answer = graph
            .edge_nucls(first)
            .subseq(0, first_overlap)
            .str()
            .into_bytes();
        assert_eq!(simple.gap_at(0), &Gap::default());

        for (i, &edge) in simple.iter().enumerate() {
            let gap = simple.gap_at(i);
            answer.truncate(answer.len().saturating_sub(gap.trash.previous as usize));
            let start = graph.edge_start(edge);
            let overlap = if i > 0 && graph.is_complex(start) {
                graph.link_length(start, simple[i - 1], edge)
            } else {
                graph.vertex_data(start).overlap() as usize
            };
            let mut overlap_after_trim = gap.overlap_after_trim(overlap);
            if overlap_after_trim < 0 {
                let missing = overlap_after_trim.unsigned_abs() as usize;
                if let Some(sequence) = &gap.gap_seq {
                    assert_eq!(sequence.len(), missing);
                    answer.extend_from_slice(sequence);
                } else {
                    answer.resize(answer.len() + missing, b'N');
                }
                overlap_after_trim = 0;
            }
            let trim = gap.trash.current as usize + overlap_after_trim as usize;
            answer.extend_from_slice(graph.edge_nucls(edge).subseq_from(trim).str().as_bytes());
        }
        answer
    }
}

pub struct TranscriptToGeneJoiner {
    min_edge_len: usize,
    path_id: HashMap<u64, usize>,
    parents: Vec<usize>,
    ranks: Vec<usize>,
}

impl TranscriptToGeneJoiner {
    pub fn new(min_edge_len: usize) -> Self {
        Self {
            min_edge_len,
            path_id: HashMap::new(),
            parents: Vec::new(),
            ranks: Vec::new(),
        }
    }

    fn make_set(&mut self, x: usize) {
        self.parents[x] = x;
        self.ranks[x] = 0;
    }

    fn join_trees(&mut self, x: usize, y: usize) {
        let x = self.find_tree(x);
        let y = self.find_tree(y);
        if x != y {
            if self.ranks[x] < self.ranks[y] {
                self.parents[x] = y;
            } else {
                self.parents[y] = x;
            }
            if self.ranks[x] == self.ranks[y] {
                self.ranks[x] += 1;
            }
        }
    }

    fn init(&mut self, paths: &PathContainer) {
        self.path_id.clear();
        self.parents.resize(paths.size(), 0);
        self.ranks.resize(paths.size(), 0);
        for (i, (path, conjugate)) in paths.iter().enumerate() {
            self.path_id.insert(path.get_id(), i);
            self.path_id.insert(conjugate.get_id(), i);
            self.make_set(i);
        }
    }

    pub fn find_tree(&mut self, x: usize) -> usize {
        if self.parents[x] != x {
            self.parents[x] = self.find_tree(self.parents[x]);
        }
        self.parents[x]
    }

    pub fn get_path_id(&self, path: &BidirectionalPath) -> usize {
        self.path_id
            .get(&path.get_id())
            .copied()
            .unwrap_or(usize::MAX)
    }

    pub fn construct(&mut self, graph: &PathGraph, paths: &PathContainer) {
        self.init(paths);
        // Static edge coverage for transcript joining. Multiplicity within a path is immaterial.
        let mut edge_paths = BTreeMap::<EdgeId, BTreeSet<u64>>::new();
        for (path, conjugate) in paths {
            for path in [path, conjugate] {
                for edge in path.iter() {
                    if graph.edge_length(edge) > self.min_edge_len {
                        edge_paths.entry(edge).or_default().insert(path.get_id());
                    }
                }
            }
        }
        for paths in edge_paths.into_values() {
            let mut paths = paths.into_iter();
            if let Some(first) = paths.next() {
                let first = self.path_id[&first];
                for next in paths {
                    self.join_trees(first, self.path_id[&next]);
                }
            }
        }
    }
}

pub trait ContigNameGenerator {
    fn preprocess(&mut self, _graph: &PathGraph, _paths: &PathContainer) {}

    fn make_contig_name(
        &mut self,
        graph: &PathGraph,
        index: usize,
        scaffold: &ScaffoldInfo<'_>,
    ) -> String;

    fn print_stats(&self, _emit: &mut dyn FnMut(&str)) {}
}

#[derive(Default)]
pub struct DefaultContigNameGenerator;

impl ContigNameGenerator for DefaultContigNameGenerator {
    fn make_contig_name(
        &mut self,
        graph: &PathGraph,
        index: usize,
        scaffold: &ScaffoldInfo<'_>,
    ) -> String {
        make_contig_id_with_coverage(
            index,
            scaffold.length(),
            scaffold.coverage(graph),
            DEFAULT_CONTIG_PREFIX,
        )
    }
}

pub struct PlasmidContigNameGenerator<'a> {
    component_counter: &'a ConnectedComponentCounter,
}

impl<'a> PlasmidContigNameGenerator<'a> {
    pub fn new(component_counter: &'a ConnectedComponentCounter) -> Self {
        Self { component_counter }
    }
}

impl ContigNameGenerator for PlasmidContigNameGenerator<'_> {
    fn make_contig_name(
        &mut self,
        graph: &PathGraph,
        index: usize,
        scaffold: &ScaffoldInfo<'_>,
    ) -> String {
        let id = DefaultContigNameGenerator.make_contig_name(graph, index, scaffold);
        add_component_id(
            &id,
            self.component_counter
                .get_component(graph, scaffold.path.front()),
        )
    }
}

pub struct TranscriptNameGenerator {
    transcript_joiner: TranscriptToGeneJoiner,
    isoform_num: HashMap<usize, usize>,
    gene_ids: HashMap<usize, usize>,
    gene_num: usize,
}

impl TranscriptNameGenerator {
    pub fn new(min_edge_len: usize) -> Self {
        Self {
            transcript_joiner: TranscriptToGeneJoiner::new(min_edge_len),
            isoform_num: HashMap::new(),
            gene_ids: HashMap::new(),
            gene_num: 0,
        }
    }

    pub fn clear(&mut self) {
        self.isoform_num.clear();
        self.gene_ids.clear();
        self.gene_num = 0;
    }

    pub fn gene_count(&self) -> usize {
        self.gene_num
    }

    pub fn isoform_count(&self) -> usize {
        self.isoform_num.values().sum()
    }
}

impl Default for TranscriptNameGenerator {
    fn default() -> Self {
        Self::new(300)
    }
}

impl ContigNameGenerator for TranscriptNameGenerator {
    fn preprocess(&mut self, graph: &PathGraph, paths: &PathContainer) {
        self.clear();
        self.transcript_joiner.construct(graph, paths);
    }

    fn make_contig_name(
        &mut self,
        graph: &PathGraph,
        index: usize,
        scaffold: &ScaffoldInfo<'_>,
    ) -> String {
        let id = self.transcript_joiner.get_path_id(scaffold.path);
        let parent = self.transcript_joiner.find_tree(id);
        let gene = self.gene_ids.entry(parent).or_insert_with(|| {
            let next = self.gene_num;
            self.gene_num += 1;
            next
        });
        let isoform = self.isoform_num.entry(parent).or_default();
        let contig_id = make_rna_contig_id(
            index,
            scaffold.length(),
            scaffold.coverage(graph),
            *gene,
            *isoform,
            DEFAULT_CONTIG_PREFIX,
        );
        *isoform += 1;
        contig_id
    }

    fn print_stats(&self, emit: &mut dyn FnMut(&str)) {
        emit(&format!("Total number of genes: {}", self.gene_count()));
        emit(&format!(
            "Total number of isoforms: {}",
            self.isoform_count()
        ));
    }
}

pub struct ScaffoldBreaker {
    min_overlap: i32,
}

impl ScaffoldBreaker {
    pub fn new(min_overlap: i32) -> Self {
        Self { min_overlap }
    }

    fn split_path(&self, graph: &Graph, path: &BidirectionalPath, result: &mut PathContainer) {
        let path = path.simple_path();
        let mut i = 0;
        while i < path.size() {
            let piece = result.create(graph, BidirectionalPath::from_edge(graph, path[i]));
            i += 1;
            while i < path.size() {
                let gap = path.gap_at(i);
                if gap.overlap_after_trim(graph.k() as usize) < self.min_overlap
                    && gap.gap_seq.is_none()
                {
                    break;
                }
                piece.push_back(graph, path[i], gap.clone());
                i += 1;
            }
        }
    }

    pub fn break_paths(&self, graph: &Graph, paths: &PathContainer, result: &mut PathContainer) {
        let _scope =
            crate::common::utils::perf::serial_time_trace::scope("ScaffoldBreaker::Break", "");
        for (path, _) in paths {
            self.split_path(graph, path, result);
        }
        result.sort_by_length(true);
    }
}
