// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::sync::{Mutex, RwLock};

use crate::common::assembly_graph::{
    core::graph::EdgeId,
    index::edge_position_index::PositionGraph,
    paths::{
        bidirectional_path::{Gap, GappedPathStorage, SimpleBidirectionalPath},
        mapping_path::{MappingPath, MappingRange},
    },
};
use crate::common::configs::config_common::InfoTree;
use crate::common::io::reads::single_read::{SingleRead, SingleReadSeq};
use crate::common::library::library_fwd::LibraryType;
use crate::common::math::xmath;
use crate::common::sequence::range::Range;

use super::long_read_storage::PathStorage;
use super::sequence_mapper::{MappingPathFixer, ReadPathFinder};
use super::sequence_mapper_notifier::SequenceMapperListener;

#[derive(Clone, Copy, Debug)]
pub struct TrustedAlignerConfig {
    pub long_read_threshold: usize,
    pub long_read_fuzzy_coverage: f64,
    pub short_read_fuzzy_coverage: f64,
}

impl Default for TrustedAlignerConfig {
    fn default() -> Self {
        Self {
            long_read_threshold: 1000,
            long_read_fuzzy_coverage: 0.95,
            short_read_fuzzy_coverage: 0.90,
        }
    }
}

impl TrustedAlignerConfig {
    pub fn load(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut config = Self::default();
        config.apply_overlay(base)?;
        for overlay in overlays {
            config.apply_overlay(overlay)?;
        }
        Ok(config)
    }

    pub fn apply_overlay(&mut self, tree: &InfoTree) -> io::Result<()> {
        if let Some(values) = tree.child("hybrid_aligner.trusted_aligner") {
            if let Some(value) = values.get_optional("long_read_threshold")? {
                self.long_read_threshold = value;
            }
            if let Some(value) = values.get_optional("long_read_fuzzy_coverage")? {
                self.long_read_fuzzy_coverage = value;
            }
            if let Some(value) = values.get_optional("short_read_fuzzy_coverage")? {
                self.short_read_fuzzy_coverage = value;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Default)]
pub struct PathWithMappingInfo {
    pub path: Vec<EdgeId>,
    pub mapping_range_onto_read: MappingRange,
}

impl PathWithMappingInfo {
    pub fn new(path: Vec<EdgeId>, mapping_range_onto_read: MappingRange) -> Self {
        Self {
            path,
            mapping_range_onto_read,
        }
    }
}

pub type PathExtractionF<'g> =
    Box<dyn Fn(&MappingPath<EdgeId>) -> Vec<PathWithMappingInfo> + Send + Sync + 'g>;

struct GappedPathExtractor<'g> {
    graph: &'g PositionGraph,
    path_fixer: MappingPathFixer<'g>,
}

impl<'g> GappedPathExtractor<'g> {
    const MIN_MAPPED_RATIO: f64 = 0.3;
    const MIN_MAPPED_LENGTH: usize = 100;

    fn new(graph: &'g PositionGraph) -> Self {
        Self {
            graph,
            path_fixer: MappingPathFixer::new(graph),
        }
    }

    fn extract(&self, mapping: &MappingPath<EdgeId>) -> Vec<PathWithMappingInfo> {
        self.extract_with(mapping, |corrected, mapping| {
            self.filter_bad_mappings(corrected, mapping)
        })
    }

    fn extract_with(
        &self,
        mapping: &MappingPath<EdgeId>,
        filter: impl FnOnce(&[EdgeId], &MappingPath<EdgeId>) -> MappingPath<EdgeId>,
    ) -> Vec<PathWithMappingInfo> {
        let corrected = self.path_fixer.delete_same_edges(mapping.simple_path());
        let filtered = filter(&corrected, mapping);
        self.find_read_path_with_gaps(&filtered)
    }

    fn filter_bad_mappings(
        &self,
        corrected: &[EdgeId],
        mapping: &MappingPath<EdgeId>,
    ) -> MappingPath<EdgeId> {
        let mut filtered = MappingPath::new();
        let mut index = 0;
        for &edge in corrected {
            let (mapped, range) = count_mapped_edge_size(edge, mapping, &mut index);
            let edge_len = self.graph.edge_length(edge);
            if mapped > Self::MIN_MAPPED_LENGTH
                || xmath::gr(mapped as f64 / edge_len as f64, Self::MIN_MAPPED_RATIO)
            {
                filtered.push_back(edge, range);
            }
        }
        filtered
    }

    fn find_read_path_with_gaps(&self, mapping: &MappingPath<EdgeId>) -> Vec<PathWithMappingInfo> {
        let Some((first, range)) = mapping.front() else {
            return Vec::new();
        };
        let mut result = Vec::new();
        let mut path = PathWithMappingInfo::new(vec![first], range);
        for i in 1..mapping.size() {
            let previous = mapping.edge_at(i - 1);
            let current = mapping.edge_at(i);
            let left = self.graph.edge_end(previous);
            let right = self.graph.edge_start(current);
            if left != right {
                let closure = self.path_fixer.try_close_gap(
                    left,
                    right,
                    MappingPathFixer::LENGTH_BOUND_DEFAULT,
                );
                if closure.is_empty() {
                    set_end_pos(&mut path, mapping.mapping_at(i - 1));
                    result.push(path);
                    path = PathWithMappingInfo::new(Vec::new(), mapping.mapping_at(i));
                } else {
                    path.path.extend(closure);
                }
            }
            path.path.push(current);
        }
        set_end_pos(&mut path, mapping.mapping_at(mapping.size() - 1));
        result.push(path);
        result
    }
}

struct GappedPathExtractorForTrustedContigs<'g> {
    base: GappedPathExtractor<'g>,
    config: TrustedAlignerConfig,
}

impl<'g> GappedPathExtractorForTrustedContigs<'g> {
    fn new(graph: &'g PositionGraph, config: TrustedAlignerConfig) -> Self {
        Self {
            base: GappedPathExtractor::new(graph),
            config,
        }
    }

    fn extract(&self, mapping: &MappingPath<EdgeId>) -> Vec<PathWithMappingInfo> {
        self.base.extract_with(mapping, |corrected, mapping| {
            self.filter_bad_mappings(corrected, mapping)
        })
    }

    fn filter_bad_mappings(
        &self,
        corrected: &[EdgeId],
        mapping: &MappingPath<EdgeId>,
    ) -> MappingPath<EdgeId> {
        let mut filtered = MappingPath::new();
        let mut index = 0;
        let ratio = GappedPathExtractor::MIN_MAPPED_RATIO;
        for &edge in corrected {
            let (mapped, mut range) = count_mapped_edge_size(edge, mapping, &mut index);
            let edge_len = self.base.graph.edge_length(edge);
            if xmath::in_bounds(ratio, mapped as f64 / edge_len as f64, ratio + 1.0) {
                if let Some((previous, previous_range)) = filtered.back() {
                    if previous == edge
                        && previous_range.mapped_range.end_pos <= range.mapped_range.start_pos
                    {
                        range.mapped_range.start_pos = previous_range.mapped_range.start_pos;
                        filtered.pop_back();
                    }
                }
                filtered.push_back(edge, range);
            }
        }
        self.remove_mappings_with_bad_total_length(&mut filtered);
        filtered
    }

    fn is_good_mapping(&self, range: Range, edge: EdgeId) -> bool {
        let edge_len = self.base.graph.edge_length(edge);
        let coverage = if edge_len > self.config.long_read_threshold {
            self.config.long_read_fuzzy_coverage
        } else {
            self.config.short_read_fuzzy_coverage
        };
        xmath::in_bounds(
            coverage,
            range.size() as f64 / edge_len as f64,
            2.0 - coverage,
        )
    }

    fn remove_mappings_with_bad_total_length(&self, path: &mut MappingPath<EdgeId>) {
        let Some(first_bad) = path
            .iter()
            .position(|(edge, range)| !self.is_good_mapping(range.mapped_range, edge))
        else {
            return;
        };
        let mut free = first_bad;
        for i in first_bad + 1..path.size() {
            let edge = path.edge_at(i);
            let range = path.mapping_at(i);
            if self.is_good_mapping(range.mapped_range, edge) {
                path.set(free, edge, range);
                free += 1;
            }
        }
        while path.size() > free {
            path.pop_back();
        }
    }
}

fn set_end_pos(path: &mut PathWithMappingInfo, range: MappingRange) {
    path.mapping_range_onto_read.initial_range.end_pos = range.initial_range.end_pos;
    path.mapping_range_onto_read.mapped_range.end_pos = range.mapped_range.end_pos;
}

fn count_mapped_edge_size(
    edge: EdgeId,
    mapping: &MappingPath<EdgeId>,
    index: &mut usize,
) -> (usize, MappingRange) {
    while mapping.edge_at(*index) != edge {
        *index += 1;
    }
    let start = *index;
    let mut total = 0;
    while *index < mapping.size() && mapping.edge_at(*index) == edge {
        total += mapping.mapping_at(*index).initial_range.size();
        *index += 1;
    }
    let first = mapping.mapping_at(start);
    let last = mapping.mapping_at(*index - 1);
    let range = MappingRange::new(
        Range {
            start_pos: first.initial_range.start_pos,
            end_pos: last.initial_range.end_pos,
        },
        Range {
            start_pos: first.mapped_range.start_pos,
            end_pos: last.mapped_range.end_pos,
        },
    );
    (total, range)
}

pub fn choose_proper_read_path_extractor(
    graph: &PositionGraph,
    lib_type: LibraryType,
    config: TrustedAlignerConfig,
) -> PathExtractionF<'_> {
    match lib_type {
        LibraryType::TrustedContigs => {
            let extractor = GappedPathExtractorForTrustedContigs::new(graph, config);
            Box::new(move |mapping| extractor.extract(mapping))
        }
        LibraryType::PathExtendContigs | LibraryType::TslReads | LibraryType::UntrustedContigs => {
            let extractor = GappedPathExtractor::new(graph);
            Box::new(move |mapping| extractor.extract(mapping))
        }
        _ => {
            let finder = ReadPathFinder::new(graph, true, MappingPathFixer::LENGTH_BOUND_DEFAULT);
            Box::new(move |mapping| {
                vec![PathWithMappingInfo::new(
                    finder.find_read_path(mapping),
                    MappingRange::default(),
                )]
            })
        }
    }
}

fn merge_paths(
    paths: &[PathWithMappingInfo],
    graph: &PositionGraph,
    read: &SingleRead,
) -> GappedPathStorage {
    let mut result = vec![SimpleBidirectionalPath::new(paths[0].path.clone())];
    let k = graph.master().k() as usize;
    let sequence = read.get_sequence_string();
    for pair in paths.windows(2) {
        let previous = &pair[0];
        let current = &pair[1];
        let previous_edge = *previous.path.last().expect("extracted path is empty");
        let range = previous.mapping_range_onto_read;
        let tail = graph
            .edge_length(previous_edge)
            .wrapping_sub(range.mapped_range.end_pos);
        let mut start = range.initial_range.end_pos.wrapping_add(tail);
        let range = current.mapping_range_onto_read;
        let end = match range
            .initial_range
            .start_pos
            .checked_sub(range.mapped_range.start_pos)
        {
            Some(end) => end,
            None => {
                start = 0;
                0
            }
        };
        if k.wrapping_add(end) < start {
            result.push(SimpleBidirectionalPath::new(current.path.clone()));
            continue;
        }
        let gap_sequence = if end > start {
            sequence[start..end.min(sequence.len())].to_vec()
        } else {
            Vec::new()
        };
        let gap =
            Gap::from_gap_sequence(gap_sequence, k.wrapping_add(end).wrapping_sub(start) as i32);
        result
            .last_mut()
            .expect("an extracted path already exists")
            .push_back_edges(&current.path, gap);
    }
    result
}

#[derive(Default)]
struct BufferedPaths {
    ordinary: PathStorage,
    trusted: GappedPathStorage,
}

struct OutputPaths<'s> {
    ordinary: &'s mut PathStorage,
    trusted: &'s mut GappedPathStorage,
}

pub struct LongReadMapper<'g, 's> {
    graph: &'g PositionGraph,
    storage: Mutex<OutputPaths<'s>>,
    buffers: RwLock<Vec<Mutex<BufferedPaths>>>,
    lib_type: LibraryType,
    path_extractor: PathExtractionF<'g>,
}

impl<'g, 's> LongReadMapper<'g, 's> {
    pub fn new(
        graph: &'g PositionGraph,
        storage: &'s mut PathStorage,
        trusted: &'s mut GappedPathStorage,
        lib_type: LibraryType,
    ) -> Self {
        Self::with_config(
            graph,
            storage,
            trusted,
            lib_type,
            TrustedAlignerConfig::default(),
        )
    }

    pub fn with_config(
        graph: &'g PositionGraph,
        storage: &'s mut PathStorage,
        trusted: &'s mut GappedPathStorage,
        lib_type: LibraryType,
        config: TrustedAlignerConfig,
    ) -> Self {
        Self {
            graph,
            storage: Mutex::new(OutputPaths {
                ordinary: storage,
                trusted,
            }),
            buffers: RwLock::new(Vec::new()),
            lib_type,
            path_extractor: choose_proper_read_path_extractor(graph, lib_type, config),
        }
    }

    pub fn g(&self) -> &PositionGraph {
        self.graph
    }

    fn process_mapping(
        &self,
        thread_index: usize,
        mapping: &MappingPath<EdgeId>,
        read: Option<&SingleRead>,
    ) {
        let paths = (self.path_extractor)(mapping);
        let buffered = self
            .buffers
            .read()
            .expect("long-read buffer list lock poisoned");
        let mut buffer = buffered[thread_index]
            .lock()
            .expect("long-read buffer lock poisoned");
        for path in &paths {
            buffer.ordinary.add_path(self.graph, &path.path, 1, false);
        }
        if let Some(read) = read {
            if self.lib_type == LibraryType::TrustedContigs && !paths.is_empty() {
                buffer.trusted.extend(merge_paths(&paths, self.graph, read));
            }
        }
    }
}

impl SequenceMapperListener for LongReadMapper<'_, '_> {
    fn start_process_library(&self, threads_count: usize) {
        *self
            .buffers
            .write()
            .expect("long-read buffer list lock poisoned") = (0..threads_count)
            .map(|_| Mutex::new(BufferedPaths::default()))
            .collect();
    }

    fn stop_process_library(&self) {
        self.buffers
            .write()
            .expect("long-read buffer list lock poisoned")
            .clear();
    }

    fn merge_buffer(&self, thread_index: usize) {
        let buffered = self
            .buffers
            .read()
            .expect("long-read buffer list lock poisoned");
        let mut buffer = buffered[thread_index]
            .lock()
            .expect("long-read buffer lock poisoned");
        let mut storage = self
            .storage
            .lock()
            .expect("long-read storage lock poisoned");
        storage.ordinary.add_storage(&buffer.ordinary);
        buffer.ordinary.clear();
        storage.trusted.append(&mut buffer.trusted);
    }

    fn process_single_read(
        &self,
        thread_index: usize,
        read: &SingleRead,
        mapping: &MappingPath<EdgeId>,
    ) {
        self.process_mapping(thread_index, mapping, Some(read));
    }

    fn process_single_read_seq(
        &self,
        thread_index: usize,
        _: &SingleReadSeq,
        mapping: &MappingPath<EdgeId>,
    ) {
        self.process_mapping(thread_index, mapping, None);
    }

    fn serialize(&self, stream: &mut dyn Write) -> io::Result<()> {
        self.storage
            .lock()
            .expect("long-read storage lock poisoned")
            .ordinary
            .bin_write(stream)
    }

    fn deserialize(&self, stream: &mut dyn Read) -> io::Result<()> {
        self.storage
            .lock()
            .expect("long-read storage lock poisoned")
            .ordinary
            .bin_read(stream)
    }

    fn merge_from_stream(&self, stream: &mut dyn Read) -> io::Result<()> {
        let mut incoming = PathStorage::default();
        incoming.bin_read(stream)?;
        self.storage
            .lock()
            .expect("long-read storage lock poisoned")
            .ordinary
            .add_storage(&incoming);
        Ok(())
    }
}
