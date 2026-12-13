// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::collections::{BTreeMap, BTreeSet};
use std::io;
use std::sync::Arc;

use crate::common::assembly_graph::{
    core::graph::EdgeId,
    handlers::edges_position_handler::EdgesPositionHandler,
    paths::{
        bidirectional_path::BidirectionalPath,
        bidirectional_path_container::BidirectionalPathSet,
        mapping_path::{MappingPath, MappingRange},
    },
};
use crate::common::library::library_data::LibraryData;
use crate::common::library::{library::DataSet, library_fwd::LibraryType};
use crate::common::math::xmath::{gr, round};
use crate::common::pipeline::{
    graph_pack::GraphPack, graph_pack_helpers::ensure_index,
    sequence_mapper_gp_api::mapper_instance,
};
use crate::common::sequence::{range::Range, sequence_tools::reverse_complement};
use crate::common::visualization::position_filler::PosFiller;

use super::path_extend::{
    paired_library::{PairedInfoLibrary, PairedLibrary, make_new_lib},
    pe_utils::GraphCoverageMap,
    scaff_supplementary::ScaffoldingUniqueEdgeStorage,
};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PathScore {
    pub misassemblies: usize,
    pub wrong_gap_size: usize,
    pub mapped_length: usize,
}

#[derive(Default)]
pub struct ChromosomeInfo {
    name: Vec<u8>,
    path: Vec<EdgeId>,
    edge_indices: BTreeMap<EdgeId, Vec<usize>>,
}

impl ChromosomeInfo {
    pub fn new(name: Vec<u8>, mapping_path: &MappingPath<EdgeId>) -> Self {
        let path = mapping_path.simple_path().to_vec();
        let mut edge_indices = BTreeMap::<_, Vec<_>>::new();
        for (index, &edge) in path.iter().enumerate() {
            edge_indices.entry(edge).or_default().push(index);
        }
        Self {
            name,
            path,
            edge_indices,
        }
    }

    pub fn multiplicity(&self, edge: EdgeId) -> usize {
        self.edge_idxs(edge).len()
    }

    pub fn is_unique(&self, edge: EdgeId) -> bool {
        self.multiplicity(edge) == 1
    }

    pub fn edge_at(&self, index: usize) -> EdgeId {
        self.path[index]
    }

    pub fn edge_idxs(&self, edge: EdgeId) -> &[usize] {
        self.edge_indices
            .get(&edge)
            .map(Vec::as_slice)
            .unwrap_or_default()
    }

    pub fn unique_edge_idx(&self, edge: EdgeId) -> usize {
        let indices = self.edge_idxs(edge);
        assert_eq!(indices.len(), 1);
        indices[0]
    }

    pub fn name(&self) -> &[u8] {
        &self.name
    }

    pub fn size(&self) -> usize {
        self.path.len()
    }
}

#[derive(Default)]
pub struct GenomeInfo {
    chromosome_infos: BTreeMap<Vec<u8>, ChromosomeInfo>,
}

impl GenomeInfo {
    pub fn add_info(&mut self, info: ChromosomeInfo) {
        assert!(!self.chromosome_infos.contains_key(info.name()));
        self.chromosome_infos.insert(info.name().to_vec(), info);
    }

    pub fn chr_info(&self, name: &[u8]) -> &ChromosomeInfo {
        &self.chromosome_infos[name]
    }

    pub fn chromosomes_by_edge(&self, edge: EdgeId) -> Vec<&[u8]> {
        self.chromosome_infos
            .values()
            .filter(|chromosome| chromosome.multiplicity(edge) != 0)
            .map(ChromosomeInfo::name)
            .collect()
    }

    pub fn multiplicity(&self, edge: EdgeId) -> usize {
        self.chromosome_infos
            .values()
            .map(|chromosome| chromosome.multiplicity(edge))
            .sum()
    }

    pub fn is_unique(&self, edge: EdgeId) -> bool {
        self.multiplicity(edge) == 1
    }

    pub fn in_unique_chromosome(&self, edge: EdgeId) -> bool {
        self.chromosomes_by_edge(edge).len() == 1
    }

    pub fn unique_chromosome_info(&self, edge: EdgeId) -> &ChromosomeInfo {
        let names = self.chromosomes_by_edge(edge);
        assert_eq!(names.len(), 1);
        self.chr_info(names[0])
    }

    pub fn unique_chromosome_idx(&self, edge: EdgeId) -> (&[u8], usize) {
        assert!(self.is_unique(edge));
        let chromosome = self.unique_chromosome_info(edge);
        (chromosome.name(), chromosome.unique_edge_idx(edge))
    }

    pub fn chromosomes(&self) -> impl ExactSizeIterator<Item = &[u8]> {
        self.chromosome_infos.keys().map(Vec::as_slice)
    }
}

fn abs_gap(first: Range, second: Range) -> usize {
    first.end_pos.abs_diff(second.start_pos)
}

pub struct GenomeConsistenceChecker<'a> {
    pack: &'a GraphPack,
    absolute_max_gap: usize,
    relative_max_gap: f64,
    unresolvable_len: usize,
    storage: &'a ScaffoldingUniqueEdgeStorage,
    long_reads_cov_map: &'a [Arc<GraphCoverageMap>],
    genome_info: GenomeInfo,
    circular_edges: BTreeSet<EdgeId>,
    reads: &'a DataSet<LibraryData>,
}

impl<'a> GenomeConsistenceChecker<'a> {
    const SIGNIFICANT_LENGTH_LOWER_LIMIT: usize = 10_000;

    pub fn new(
        pack: &'a mut GraphPack,
        max_gap: usize,
        relative_max_gap: f64,
        unresolvable_len: usize,
        storage: &'a ScaffoldingUniqueEdgeStorage,
        long_reads_cov_map: &'a [Arc<GraphCoverageMap>],
        reads: &'a DataSet<LibraryData>,
    ) -> io::Result<Self> {
        if pack.genome.size() != 0 {
            ensure_index(pack)?;
        }
        let handler = pack.edge_positions_handler();
        pack.set_attached(handler, true);
        let mut checker = Self {
            pack,
            absolute_max_gap: max_gap,
            relative_max_gap,
            unresolvable_len,
            storage,
            long_reads_cov_map,
            genome_info: GenomeInfo::default(),
            circular_edges: BTreeSet::new(),
            reads,
        };
        checker.fill()?;
        Ok(checker)
    }

    fn consequent(&self, first: MappingRange, second: MappingRange) -> bool {
        let max_gap = abs_gap(first.initial_range, second.initial_range)
            .max(abs_gap(first.mapped_range, second.mapped_range));
        if max_gap > self.absolute_max_gap {
            return false;
        }
        let length = first
            .initial_range
            .size()
            .min(first.mapped_range.size())
            .max(second.initial_range.size().min(second.mapped_range.size()));
        max_gap <= round(self.relative_max_gap * length as f64) as usize
    }

    pub fn count_misassemblies(&self, path: &BidirectionalPath) -> PathScore {
        let score = self.internal_count_misassemblies(path);
        if path.is_empty() {
            eprintln!("0 length path in GenomeConsistenceChecker");
            return PathScore::default();
        }
        let total_length = path.length_at(0);
        if total_length > score.mapped_length * 2 {
            if total_length > Self::SIGNIFICANT_LENGTH_LOWER_LIMIT {
                eprintln!(
                    "For path length {total_length} mapped less than half of the path, skipping"
                );
            }
            PathScore::default()
        } else {
            score
        }
    }

    fn construct_edge_order(&self, chromosome: &[u8]) -> MappingPath<EdgeId> {
        let mut positions = Vec::new();
        for edge in self.storage.iter() {
            let mappings = self
                .pack
                .edge_positions
                .get_edge_positions_for_contig(edge, chromosome);
            assert!(
                mappings.len() <= 1,
                "unique edge {edge} has multiple mappings"
            );
            if let Some(&mapping) = mappings.first() {
                positions.push((edge, mapping));
            }
        }
        positions.sort_unstable_by_key(|(_, mapping)| mapping.initial_range.start_pos);
        MappingPath::from_pairs(positions)
    }

    fn report_edge(&self, edge: EdgeId, weight: f64) {
        let graph = &self.pack.graph;
        eprintln!(
            "Edge {edge} weight {weight} len {} cov {}",
            graph.edge_length(edge),
            graph.coverage(edge)
        );
        if self.genome_info.multiplicity(edge) == 0 {
            eprintln!(" no chromosome position");
        } else {
            let (chromosome, index) = self.genome_info.unique_chromosome_idx(edge);
            eprintln!(
                "Chromosome {} index {index}",
                String::from_utf8_lossy(chromosome)
            );
        }
    }

    fn report_variants(&self, sorted_weights: &mut [(f64, EdgeId)]) {
        const REPORT_LIMIT: usize = 4;
        sorted_weights.sort_unstable_by(|(left_weight, left), (right_weight, right)| {
            right_weight
                .total_cmp(left_weight)
                .then_with(|| right.cmp(left))
        });
        if sorted_weights.is_empty() {
            eprintln!("No uniqueness info");
            return;
        }
        eprintln!("First candidate:");
        for &(weight, edge) in sorted_weights.iter().take(REPORT_LIMIT) {
            self.report_edge(edge, weight);
        }
        if let Some(additional) = sorted_weights
            .get(REPORT_LIMIT..)
            .filter(|weights| !weights.is_empty())
        {
            let weight: f64 = additional.iter().map(|&(weight, _)| weight).sum();
            eprintln!(
                "Additional weight {weight} of {} candidates",
                additional.len()
            );
        }
    }

    fn report_path_end_by_long_lib(
        &self,
        covering_paths: BidirectionalPathSet,
        current_edge: EdgeId,
    ) {
        let mut sorted_weights = Vec::new();
        for covered in covering_paths.into_iter().filter_map(|path| path.upgrade()) {
            let weight = covered.get_weight();
            if !gr(weight, 1.0) {
                continue;
            }
            let mut next_weights = BTreeMap::<_, f64>::new();
            for edge in covered
                .iter()
                .skip_while(|&edge| edge != current_edge)
                .skip(1)
            {
                if self.pack.graph.edge_length(edge) >= self.storage.min_length() {
                    *next_weights.entry(edge).or_default() += weight;
                }
            }
            sorted_weights.extend(
                next_weights
                    .into_iter()
                    .map(|(edge, weight)| (weight, edge)),
            );
        }
        eprintln!("Looking on long reads, last long edge:");
        self.report_variants(&mut sorted_weights);
    }

    fn report_path_end_by_paired_lib(
        &self,
        paired_lib: &dyn PairedInfoLibrary,
        current_edge: EdgeId,
    ) {
        let mut edges = BTreeSet::new();
        paired_lib.find_jump_edges(
            current_edge,
            &mut edges,
            i32::MIN,
            i32::MAX,
            self.storage.min_length(),
        );
        let mut sorted_weights: Vec<_> = edges
            .into_iter()
            .filter_map(|edge| {
                let weight =
                    paired_lib.count_paired_info_in_range(current_edge, edge, i32::MIN, i32::MAX);
                gr(weight, 1.0).then_some((weight, edge))
            })
            .collect();
        eprintln!("Looking on lib IS {}", paired_lib.get_is());
        self.report_variants(&mut sorted_weights);
    }

    fn paired_library(&self, index: usize) -> Option<PairedLibrary<'_>> {
        let library = &self.reads.libraries()[index];
        let graph = &self.pack.graph;
        if library.is_mate_pair() {
            Some(make_new_lib(
                graph,
                library,
                &self.pack.unclustered_indices[index],
            ))
        } else if library.library_type() == LibraryType::PairedEnd {
            Some(make_new_lib(
                graph,
                library,
                &self.pack.clustered_indices[index],
            ))
        } else {
            None
        }
    }

    pub fn check_path_end(&self, path: &BidirectionalPath) {
        let Some(current_edge) = path.iter().rev().find(|&edge| self.storage.is_unique(edge))
        else {
            return;
        };
        if self.genome_info.multiplicity(current_edge) != 0 {
            let chromosome = self.genome_info.unique_chromosome_info(current_edge);
            let index = chromosome.unique_edge_idx(current_edge);
            if index == 0 || index == chromosome.size() {
                return;
            }
        }

        eprintln!("Path length {} ended, last unique:", path.length());
        self.report_edge(current_edge, -1.0);
        for (index, library) in self.reads.libraries().iter().enumerate() {
            if let Some(paired_lib) = self.paired_library(index) {
                self.report_path_end_by_paired_lib(paired_lib.as_ref(), current_edge);
            } else if library.is_long_read_lib()
                && let Some(coverage) = self.long_reads_cov_map.get(index)
            {
                self.report_path_end_by_long_lib(
                    coverage.get_covering_paths(current_edge),
                    current_edge,
                );
            }
        }
    }

    fn get_supporting_path_count(&self, first: EdgeId, second: EdgeId, lib_index: usize) -> usize {
        let Some(coverage) = self.long_reads_cov_map.get(lib_index) else {
            return 0;
        };
        coverage
            .get_covering_paths(first)
            .into_iter()
            .filter_map(|path| {
                let covered = path.upgrade()?;
                let weight = covered.get_weight();
                let next = covered
                    .iter()
                    .skip_while(|&edge| edge != first)
                    .skip(1)
                    .find(|&edge| self.storage.is_unique(edge));
                (gr(weight, 1.0) && next == Some(second)).then_some(weight as usize)
            })
            .sum()
    }

    fn print_misassembly_info(&self, first: EdgeId, second: EdgeId) {
        let graph = &self.pack.graph;
        let first_chromosome = self.genome_info.unique_chromosome_info(first);
        let second_chromosome = self.genome_info.unique_chromosome_info(second);
        let first_index = first_chromosome.unique_edge_idx(first);
        let second_index = second_chromosome.unique_edge_idx(second);
        let true_next = first_chromosome.edge_at((first_index + 1) % first_chromosome.size());
        let true_prev = second_chromosome
            .edge_at((second_index + second_chromosome.size() - 1) % second_chromosome.size());
        eprintln!(
            "Next genomic edge {true_next} len {} prev {true_prev} len {}",
            graph.edge_length(true_next),
            graph.edge_length(true_prev)
        );
        if first_chromosome.name() == second_chromosome.name() && first_index < second_index {
            eprintln!("Same chromosome large forward jump misassembly");
        } else if first_chromosome.name() == second_chromosome.name() && first_index > second_index
        {
            eprintln!("Backward jump misassembly");
        } else if first_chromosome.name().get(1..) == second_chromosome.name().get(1..) {
            let direction = if first_index + second_index + 2 > first_chromosome.size() {
                "backwards"
            } else {
                "forward"
            };
            eprintln!(
                "Inversion {direction} misassembly, chr edge size {}",
                first_chromosome.size()
            );
        } else if first_index + 1 == first_chromosome.size() || second_index == 0 {
            let side = if second_index == 0 { "start" } else { "end" };
            eprintln!("Chromosome {side} misassembly");
        } else {
            eprintln!("Something else misassembly");
        }

        for (index, library) in self.reads.libraries().iter().enumerate() {
            if let Some(paired_lib) = self.paired_library(index) {
                eprintln!("for lib {index} IS{}", paired_lib.get_is());
                eprintln!(
                    "Misassembly weight regardless of dists: {}",
                    paired_lib.count_paired_info_in_range(first, second, -1_000_000, 1_000_000)
                );
                eprintln!(
                    "Next weight {}",
                    paired_lib.count_paired_info_in_range(first, true_next, -1_000_000, 1_000_000)
                );
                eprintln!(
                    "Prev weight {}",
                    paired_lib.count_paired_info_in_range(true_prev, second, -1_000_000, 1_000_000)
                );
            } else if library.is_long_read_lib() {
                eprintln!("for lib {index} of long reads:");
                eprintln!(
                    "Misassembly weight {}",
                    self.get_supporting_path_count(first, second, index)
                );
                eprintln!(
                    "Next weight {}",
                    self.get_supporting_path_count(first, true_next, index)
                );
                eprintln!(
                    "Prev weight {}",
                    self.get_supporting_path_count(true_prev, second, index)
                );
            }
        }
    }

    fn classify_position(
        &self,
        prev_pos: usize,
        cur_pos: usize,
        path: &BidirectionalPath,
        result: &mut PathScore,
    ) {
        let edge = path.at(cur_pos);
        let chromosome = self.genome_info.unique_chromosome_info(edge);
        let current_index = chromosome.unique_edge_idx(edge);
        let current_range = self
            .pack
            .edge_positions
            .get_unique_edge_position(edge, chromosome.name());
        let previous_edge = path.at(prev_pos);
        let previous_chromosome = self.genome_info.unique_chromosome_info(previous_edge);
        let previous_index = previous_chromosome.unique_edge_idx(previous_edge);
        let previous_range = self
            .pack
            .edge_positions
            .get_unique_edge_position(previous_edge, previous_chromosome.name());
        let same_chromosome = chromosome.name() == previous_chromosome.name();

        result.mapped_length += current_range.mapped_range.size();
        if same_chromosome && current_index == previous_index + 1 {
            let genome_distance = (current_range.initial_range.start_pos as i32)
                .wrapping_sub(previous_range.initial_range.end_pos as i32);
            let path_distance = (path.length_at(prev_pos) as i32)
                .wrapping_sub(path.length_at(cur_pos) as i32)
                .wrapping_add(current_range.mapped_range.start_pos as i32)
                .wrapping_sub(previous_range.mapped_range.end_pos as i32);
            let scale = 1.0 + self.relative_max_gap;
            if genome_distance.abs_diff(path_distance) as usize > self.absolute_max_gap
                && (f64::from(genome_distance) * scale < f64::from(path_distance)
                    || f64::from(path_distance) * scale < f64::from(genome_distance))
            {
                result.wrong_gap_size += 1;
            }
        } else if same_chromosome
            && (self.circular_edges.contains(&previous_edge) || self.circular_edges.contains(&edge))
        {
            eprintln!("Skipping fake(circular) misassembly");
        } else if same_chromosome
            && current_index > previous_index
            && previous_range.initial_range.end_pos + Self::SIGNIFICANT_LENGTH_LOWER_LIMIT
                > current_range.initial_range.start_pos
        {
            eprintln!("Local misassembly between edges: {previous_edge} and {edge}");
            let length: usize = (previous_index + 1..current_index)
                .map(|index| self.pack.graph.edge_length(chromosome.edge_at(index)))
                .sum();
            eprintln!(
                "Jumped over {} uniques of total length: {length}",
                current_index - previous_index - 1
            );
        } else if self.is_close_to_end(previous_range, previous_chromosome)
            && self.is_close_to_start(current_range)
        {
            eprintln!(
                "Skipping fake misassembly - connected {} and {}",
                String::from_utf8_lossy(previous_chromosome.name()),
                String::from_utf8_lossy(chromosome.name())
            );
        } else {
            eprintln!("Extensive misassembly between edges: {previous_edge} and {edge}");
            eprintln!("Ranges: {previous_range} and {current_range}");
            eprintln!(
                "Genomic positions: {previous_index}, {} and {current_index}, {} resp.",
                String::from_utf8_lossy(previous_chromosome.name()),
                String::from_utf8_lossy(chromosome.name())
            );
            self.print_misassembly_info(previous_edge, edge);
            result.misassemblies += 1;
        }
    }

    fn is_close_to_end(&self, range: MappingRange, chromosome: &ChromosomeInfo) -> bool {
        let last_range = self
            .pack
            .edge_positions
            .get_unique_edge_position(chromosome.edge_at(chromosome.size() - 1), chromosome.name());
        range.initial_range.end_pos + Self::SIGNIFICANT_LENGTH_LOWER_LIMIT
            > last_range.initial_range.end_pos
    }

    fn is_close_to_start(&self, range: MappingRange) -> bool {
        range.initial_range.start_pos <= Self::SIGNIFICANT_LENGTH_LOWER_LIMIT
    }

    fn internal_count_misassemblies(&self, path: &BidirectionalPath) -> PathScore {
        let mut result = PathScore::default();
        let mut previous = None;
        for (index, edge) in path.iter().enumerate() {
            if self.genome_info.multiplicity(edge) != 0 {
                if let Some(previous) = previous {
                    self.classify_position(previous, index, path, &mut result);
                }
                previous = Some(index);
            }
        }
        result
    }

    fn find_best_range_sequence(&self, mappings: &BTreeSet<MappingRange>) -> Vec<MappingRange> {
        let mut mappings: Vec<_> = mappings.iter().copied().collect();
        if mappings.is_empty() {
            return mappings;
        }
        mappings.sort_unstable_by_key(|mapping| mapping.mapped_range.start_pos);
        let mut successors = vec![Vec::new(); mappings.len()];
        for (i, &first) in mappings.iter().enumerate() {
            for (j, &second) in mappings.iter().enumerate().skip(i + 1) {
                if self.consequent(first, second) {
                    successors[i].push(j);
                } else if second.mapped_range.start_pos
                    > first.mapped_range.end_pos + self.absolute_max_gap
                {
                    break;
                }
            }
        }

        let mut scores: Vec<_> = mappings
            .iter()
            .map(|mapping| mapping.initial_range.size())
            .collect();
        let mut predecessor = vec![None; mappings.len()];
        for (i, successors) in successors.iter().enumerate() {
            for &j in successors {
                let score = scores[i] + mappings[j].initial_range.size();
                if scores[j] < score {
                    scores[j] = score;
                    predecessor[j] = Some(i);
                }
            }
        }
        let mut best = 0;
        for (index, &score) in scores.iter().enumerate() {
            if score > scores[best] {
                best = index;
            }
        }

        let mut answer = Vec::new();
        let mut current = Some(best);
        while let Some(index) = current {
            answer.push(mappings[index]);
            current = predecessor[index];
        }
        answer.reverse();
        answer
    }

    pub fn edge_labels(&self) -> BTreeMap<EdgeId, String> {
        let mut labels = BTreeMap::new();
        for chromosome in self.genome_info.chromosomes() {
            let info = self.genome_info.chr_info(chromosome);
            for &edge in &info.path {
                let range = self
                    .pack
                    .edge_positions
                    .get_unique_edge_position(edge, chromosome);
                // The native label's order counter stays at zero.
                let label = format!(
                    "{}order: 0\n mapped range: {} : {}\n init range: {} : {}\n",
                    String::from_utf8_lossy(chromosome),
                    range.mapped_range.start_pos,
                    range.mapped_range.end_pos,
                    range.initial_range.start_pos,
                    range.initial_range.end_pos,
                );
                assert!(labels.insert(edge, label).is_none());
            }
        }
        labels
    }

    pub fn fill(&mut self) -> io::Result<()> {
        self.pack.edge_positions.clear();
        self.genome_info = GenomeInfo::default();
        self.circular_edges.clear();
        let temporary_positions = EdgesPositionHandler::new(0, 0);
        let filler = PosFiller::new(mapper_instance(self.pack), &temporary_positions);
        let chromosomes = self.pack.genome.get_chromosomes();
        for chromosome in &chromosomes {
            let forward_name = chromosome_label(b"0_", &chromosome.name);
            let reverse_name = chromosome_label(b"1_", &chromosome.name);
            filler.process_string(&chromosome.sequence, &forward_name)?;
            filler.process_string(&reverse_complement(&chromosome.sequence), &reverse_name)?;
        }

        for edge in self.storage.iter() {
            self.fill_pos(edge, &temporary_positions);
        }

        let mut theoretical_lengths = Vec::new();
        for prefix in [b"0_", b"1_"] {
            for chromosome in &chromosomes {
                let label = chromosome_label(prefix, &chromosome.name);
                let path = self.construct_edge_order(&label);
                self.genome_info.add_info(ChromosomeInfo::new(label, &path));
                theoretical_lengths.extend(self.mapped_regions(&path));
            }
        }
        self.theoretic_len_stats(theoretical_lengths);
        Ok(())
    }

    fn theoretic_len_stats(&self, mut lengths: Vec<usize>) {
        let total: usize = lengths.iter().sum();
        lengths.sort_unstable_by(|a, b| b.cmp(a));
        eprintln!(
            "Assuming gaps of length > {} unresolvable..",
            self.storage.min_length()
        );
        let mut current = 0;
        for (index, length) in lengths.into_iter().enumerate() {
            current += length;
            if current >= total / 2 {
                eprintln!("Rough estimates on N50/L50:{length} / {index} with len {total}");
                break;
            }
        }
    }

    fn total_aligned_lengths(
        &self,
        positions: &EdgesPositionHandler,
        edge: EdgeId,
    ) -> BTreeMap<Vec<u8>, usize> {
        let mut lengths = BTreeMap::new();
        for position in positions.get_edge_positions(edge) {
            *lengths.entry(position.contig_id).or_default() += position.mr.initial_range.size();
        }
        lengths
    }

    fn mapped_regions(&self, path: &MappingPath<EdgeId>) -> Vec<usize> {
        let Some((_, first)) = path.front() else {
            return Vec::new();
        };
        let mut region_start = first.initial_range.start_pos;
        let mut previous_end = first.initial_range.end_pos;
        let mut regions = Vec::new();
        for (i, (edge, mapping)) in path.iter().enumerate() {
            let range = mapping.initial_range;
            eprintln!(
                "Pos: {i} init_range {range} mapped to edge {} range {}",
                self.pack.graph.edge_str(edge),
                mapping.mapped_range
            );
            if i > 0 && range.start_pos.wrapping_sub(previous_end) > self.unresolvable_len {
                eprintln!("Large gap {}", range.start_pos.wrapping_sub(previous_end));
                regions.push(previous_end.wrapping_sub(region_start));
                region_start = range.start_pos;
            }
            previous_end = range.end_pos;
        }
        regions.push(previous_end.wrapping_sub(region_start));
        regions
    }

    fn fill_pos(&mut self, edge: EdgeId, temporary_positions: &EdgesPositionHandler) {
        let Some((chromosome, total_mapped)) =
            self.chromosome_by_unique_edge(edge, temporary_positions)
        else {
            return;
        };
        let positions = temporary_positions.get_edge_positions_for_contig(edge, &chromosome);
        let (mapping, used_length) = self.merge(&self.find_best_range_sequence(&positions));
        assert!(total_mapped >= used_length);
        let edge_length = self.pack.graph.edge_length(edge);
        if (total_mapped - used_length) * 10 >= edge_length {
            eprintln!("Edge {edge} length {edge_length} is potentially misassembled! mappings:");
            for mapping in positions {
                eprintln!(
                    "mp_range {} - {} init_range {} - {}",
                    mapping.mapped_range.start_pos,
                    mapping.mapped_range.end_pos,
                    mapping.initial_range.start_pos,
                    mapping.initial_range.end_pos,
                );
                if mapping.initial_range.start_pos < self.absolute_max_gap {
                    eprintln!("Fake(linear order) misassembly on edge {edge}");
                    self.circular_edges.insert(edge);
                }
            }
        }
        self.pack
            .edge_positions
            .add_edge_position(edge, chromosome, mapping);
    }

    fn merge(&self, mappings: &[MappingRange]) -> (MappingRange, usize) {
        let (&first, remaining) = mappings.split_first().expect("at least one mapping");
        let mut range = first;
        let mut total_mapped = range.initial_range.size();
        for next in remaining {
            total_mapped += next.initial_range.size();
            range = range.merge(next);
        }
        (range, total_mapped)
    }

    fn chromosome_by_unique_edge(
        &self,
        edge: EdgeId,
        temporary_positions: &EdgesPositionHandler,
    ) -> Option<(Vec<u8>, usize)> {
        let lengths = self.total_aligned_lengths(temporary_positions, edge);
        let edge_length = self.pack.graph.edge_length(edge) as f64;
        let distinct_mapped_lengths: BTreeSet<_> = lengths.values().copied().collect();
        let total = distinct_mapped_lengths.into_iter().sum();
        if total > round(edge_length * 1.5) as usize {
            eprintln!("Edge {edge} was not unique due to the references, excluding");
            return None;
        }
        let (chromosome, length) = lengths.into_iter().max_by(
            |(first_name, first_length), (second_name, second_length)| {
                first_length
                    .cmp(second_length)
                    .then_with(|| second_name.cmp(first_name))
            },
        )?;
        (length >= round(edge_length * 0.5) as usize && length > 0).then_some((chromosome, total))
    }
}

fn chromosome_label(prefix: &[u8], name: &[u8]) -> Vec<u8> {
    [prefix, name].concat()
}
