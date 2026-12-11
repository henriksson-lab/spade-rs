// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::io;
use std::path::{Path, PathBuf};

use crate::common::alignment::{
    edge_index::EdgeIndex,
    kmer_mapper::KmerMapper,
    sequence_mapper::{BasicSequenceMapper, MappingPathFixer, ReadPathFinder},
    sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph},
    handlers::edges_position_handler::EdgesPositionHandler,
};
use crate::common::io::{
    append_suffix,
    binary::{graph_pack::BasePackIo, io_base::IoBase},
};
use crate::common::pipeline::{
    graph_pack::{GraphPack, GraphPackOptions},
    graph_pack_helpers::{ensure_basic_mapping, ensure_pos},
    sequence_mapper_gp_api::mapper_instance,
};
use crate::common::sequence::sequence::Sequence;
use crate::common::visualization::position_filler::PosFiller;
use crate::include::k_range::{MAX_K, MIN_K};

use super::environment::Environment;

pub struct DebruijnEnvironment {
    base: Environment,
    picture_counter: usize,
    folder: PathBuf,
    file_name_base: String,
    max_vertices: usize,
    edge_length_bound: usize,
    graph_pack: GraphPack,
    direct_reference_edges: BTreeSet<EdgeId>,
    reverse_reference_edges: BTreeSet<EdgeId>,
}

impl DebruijnEnvironment {
    pub fn new(
        name: String,
        path: PathBuf,
        k: u32,
        workdir: &Path,
        options: GraphPackOptions,
    ) -> io::Result<Self> {
        let mut graph_pack = GraphPack::new(k, workdir, &[] as &[&[u8]], options, true);
        BasePackIo::default().load(&path, &mut graph_pack)?;
        graph_pack.set_attached(graph_pack.kmer_mapper_handler(), true);
        ensure_basic_mapping(&mut graph_pack, true)?;
        let folder = PathBuf::from(format!("pictures_{name}"));
        let mut env = Self {
            base: Environment::new(name, path),
            picture_counter: 0,
            folder,
            file_name_base: "picture".to_owned(),
            max_vertices: 40,
            edge_length_bound: 1000,
            graph_pack,
            direct_reference_edges: BTreeSet::new(),
            reverse_reference_edges: BTreeSet::new(),
        };
        env.load_from_gp()?;
        Ok(env)
    }

    pub fn is_correct(&self) -> bool {
        let k = self.k_value();
        append_suffix(self.path(), ".grseq").is_file()
            && (MIN_K..MAX_K).contains(&(k as usize))
            && k % 2 == 1
    }

    pub fn load_from_gp(&mut self) -> io::Result<()> {
        let genome = self.genome();
        let mapper = self.mapper();
        let direct = mapper.map_sequence(&genome, false);
        let reverse = mapper.map_sequence(&genome.reverse_complement(), false);
        self.direct_reference_edges = direct.simple_path().iter().copied().collect();
        self.reverse_reference_edges = reverse.simple_path().iter().copied().collect();
        self.reset_positions()
    }

    pub fn load_new_genome(&mut self, genome: &Sequence) -> io::Result<()> {
        self.graph_pack.genome.set_sequence(genome);
        self.reset_positions()
    }

    pub fn reset_positions(&mut self) -> io::Result<()> {
        ensure_pos(&mut self.graph_pack)
    }

    pub fn get_formatted_picture_counter(&self) -> String {
        format!("{:04}", self.picture_counter)
    }

    pub fn inc_pic_counter(&mut self) {
        self.picture_counter += 1;
    }

    pub fn name(&self) -> &str {
        self.base.name()
    }

    pub fn path(&self) -> &Path {
        self.base.path()
    }

    pub fn str(&self) -> String {
        self.base.str()
    }

    pub fn k_value(&self) -> u32 {
        self.graph_pack.k()
    }

    pub fn graph(&self) -> &Graph {
        &self.graph_pack.graph
    }

    pub fn graph_pack(&self) -> &GraphPack {
        &self.graph_pack
    }

    pub fn graph_pack_mut(&mut self) -> &mut GraphPack {
        &mut self.graph_pack
    }

    pub fn genome(&self) -> Sequence {
        self.graph_pack.genome.get_sequence()
    }

    pub fn mapper(&self) -> BasicSequenceMapper<'_> {
        mapper_instance(&self.graph_pack)
    }

    pub fn path_finder(&self) -> ReadPathFinder<'_> {
        ReadPathFinder::new(self.graph(), true, MappingPathFixer::LENGTH_BOUND_DEFAULT)
    }

    pub fn index(&self) -> &EdgeIndex {
        &self.graph_pack.edge_index
    }

    pub fn kmer_mapper(&self) -> &KmerMapper {
        &self.graph_pack.kmer_mapper
    }

    pub fn set_max_vertices(&mut self, max_vertices: usize) {
        self.max_vertices = max_vertices;
    }

    pub fn max_vertices(&self) -> usize {
        self.max_vertices
    }

    pub fn set_folder(&mut self, folder: PathBuf) {
        self.folder = folder;
    }

    pub fn folder(&self) -> &Path {
        &self.folder
    }

    pub fn set_file_name(&mut self, file_name: String) {
        self.file_name_base = file_name;
    }

    pub fn file_name(&self) -> &str {
        &self.file_name_base
    }

    pub fn edge_length_bound(&self) -> usize {
        self.edge_length_bound
    }

    pub fn filler(&self) -> PosFiller<'_, BasicSequenceMapper<'_>> {
        PosFiller::new(self.mapper(), &self.graph_pack.edge_positions)
    }

    pub fn labeler(&self) -> &EdgesPositionHandler {
        &self.graph_pack.edge_positions
    }

    pub fn edge_color(&self, edge: EdgeId) -> &'static str {
        match (
            self.direct_reference_edges.contains(&edge),
            self.reverse_reference_edges.contains(&edge),
        ) {
            (true, true) => "red:blue",
            (true, false) => "red",
            (false, true) => "blue",
            (false, false) => "black",
        }
    }
}
