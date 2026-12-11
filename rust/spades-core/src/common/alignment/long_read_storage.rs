// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::borrow::Borrow;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::ops::{Index, IndexMut};
use std::path::Path;

use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::io::binary::{Serializer, bin_read, bin_write};

#[derive(Clone, Debug)]
pub struct PathInfo {
    path: Vec<EdgeId>,
    weight: usize,
}

impl PathInfo {
    pub fn path(&self) -> &[EdgeId] {
        &self.path
    }

    pub fn path_mut(&mut self) -> &mut Vec<EdgeId> {
        &mut self.path
    }

    pub fn weight(&self) -> usize {
        self.weight
    }

    pub fn increase_weight(&mut self, addition: i32) {
        self.weight = self.weight.wrapping_add_signed(addition as isize);
    }

    pub fn new(path: Vec<EdgeId>, weight: usize) -> Self {
        Self { path, weight }
    }

    pub fn str(&self) -> String {
        let mut output = String::new();
        for edge in &self.path {
            write!(&mut output, "{} ", edge.int_id()).expect("writing to a String cannot fail");
        }
        output
    }
}

impl Borrow<[EdgeId]> for PathInfo {
    fn borrow(&self) -> &[EdgeId] {
        self.path()
    }
}

impl PartialEq for PathInfo {
    fn eq(&self, other: &Self) -> bool {
        self.path == other.path
    }
}

impl Eq for PathInfo {}

impl Ord for PathInfo {
    fn cmp(&self, other: &Self) -> Ordering {
        self.path.cmp(&other.path)
    }
}

impl PartialOrd for PathInfo {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ContinuationStats {
    pub noncontinued: usize,
    pub long_gapped: usize,
    pub continued: usize,
}

#[derive(Default)]
pub struct PathStorage {
    inner_index: BTreeMap<EdgeId, BTreeSet<PathInfo>>,
    size: usize,
}

impl PathStorage {
    const LONG_EDGE_FOR_STATS: usize = 500;

    fn hidden_add_path(&mut self, path: &[EdgeId], weight: i32) {
        let Some(&first) = path.first() else { return };
        let paths = self.inner_index.entry(first).or_default();
        if let Some(mut found) = paths.take(path) {
            found.increase_weight(weight);
            paths.insert(found);
        } else {
            paths.insert(PathInfo::new(path.to_vec(), weight as usize));
            self.size += 1;
        }
    }

    pub fn replace_edges(&mut self, old_to_new: &BTreeMap<EdgeId, EdgeId>) {
        for (old_first, paths) in std::mem::take(&mut self.inner_index) {
            let first = old_to_new.get(&old_first).copied().unwrap_or(old_first);
            let mut updated = BTreeSet::new();
            for mut info in paths {
                for edge in info.path_mut() {
                    if let Some(&replacement) = old_to_new.get(edge) {
                        *edge = replacement;
                    }
                }
                updated.insert(info);
            }
            let target = self.inner_index.entry(first).or_default();
            for info in updated {
                target.insert(info);
            }
        }
        self.size = self.inner_index.values().map(BTreeSet::len).sum();
    }

    pub fn add_path(&mut self, graph: &PositionGraph, path: &[EdgeId], weight: i32, add_rc: bool) {
        self.hidden_add_path(path, weight);
        if add_rc {
            let reverse: Vec<_> = path
                .iter()
                .rev()
                .map(|&edge| graph.conjugate_edge(edge))
                .collect();
            self.hidden_add_path(&reverse, weight);
        }
    }

    pub fn dump_to_file(&self, graph: &Graph, filename: &Path) -> io::Result<()> {
        self.dump_to_file_with_stats(graph, filename, &BTreeMap::new(), 1, false)?;
        Ok(())
    }

    pub fn bin_write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.inner_index.len())?;
        for paths in self.inner_index.values() {
            bin_write(stream, &paths.len())?;
            for path in paths {
                bin_write(stream, &path.weight())?;
                bin_write(stream, &path.path)?;
            }
        }
        Ok(())
    }

    pub fn bin_read<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        let mut loaded = Self::default();
        let groups: usize = bin_read(stream)?;
        for _ in 0..groups {
            let count: usize = bin_read(stream)?;
            for _ in 0..count {
                let weight: usize = bin_read(stream)?;
                let path: Vec<EdgeId> = bin_read(stream)?;
                loaded.hidden_add_path(&path, weight as i32);
            }
        }
        *self = loaded;
        Ok(())
    }

    pub fn dump_to_file_with_stats(
        &self,
        graph: &Graph,
        filename: &Path,
        replacement: &BTreeMap<EdgeId, EdgeId>,
        stats_weight_cutoff: usize,
        need_log: bool,
    ) -> io::Result<Option<ContinuationStats>> {
        let mut stream = BufWriter::new(File::create(filename)?);
        let mut continued_edges = BTreeSet::new();
        for paths in self.inner_index.values() {
            writeln!(stream, "{}", paths.len())?;
            for path in paths {
                write!(
                    stream,
                    " Weight: {} length: {} ",
                    path.weight(),
                    path.path().len()
                )?;
                for (i, &edge) in path.path().iter().enumerate() {
                    if need_log && i + 1 < path.path().len() && path.weight() > stats_weight_cutoff
                    {
                        continued_edges.insert(edge);
                    }
                    write!(stream, "{}({}) ", edge.int_id(), graph.edge_length(edge))?;
                }
                writeln!(stream)?;
            }
            writeln!(stream)?;
        }
        stream.flush()?;

        if !need_log {
            return Ok(None);
        }
        let mut stats = ContinuationStats::default();
        for edge in graph.edges() {
            if graph.edge_length(edge) <= Self::LONG_EDGE_FOR_STATS
                || graph.is_dead_end(graph.edge_end(edge))
            {
                continue;
            }
            if continued_edges.contains(&edge) {
                stats.continued += 1;
            } else if let Some(replacement_edge) = replacement.get(&edge) {
                if !continued_edges.contains(replacement_edge) {
                    stats.long_gapped += 1;
                }
            } else {
                stats.noncontinued += 1;
            }
        }
        Ok(Some(stats))
    }

    pub fn save_all_paths(&self, output: &mut Vec<PathInfo>) {
        for paths in self.inner_index.values() {
            output.extend(paths.iter().cloned());
        }
    }

    pub fn load_from_file(
        &mut self,
        graph: &Graph,
        filename: &Path,
        force_exists: bool,
    ) -> io::Result<()> {
        let file = match File::open(filename) {
            Err(error) if !force_exists && error.kind() == io::ErrorKind::NotFound => return Ok(()),
            opened => opened?,
        };
        let mut lines = BufReader::new(file).lines();
        let mut parsed = Vec::new();
        while let Some(line) = lines.next().transpose()? {
            let line = line.trim();
            if line.is_empty() {
                continue;
            }
            let count: i32 = line
                .parse()
                .map_err(|_| invalid_dump("invalid path group size"))?;
            for _ in 0..count {
                let line = lines
                    .next()
                    .transpose()?
                    .ok_or_else(|| invalid_dump("missing path record"))?;
                parsed.push(parse_path_record(graph, &line)?);
            }
        }
        for (path, weight) in parsed {
            self.hidden_add_path(&path, weight);
        }
        Ok(())
    }

    pub fn add_storage(&mut self, to_add: &Self) {
        for paths in to_add.inner_index.values() {
            for path in paths {
                self.hidden_add_path(path.path(), path.weight() as i32);
            }
        }
    }

    pub fn clear(&mut self) {
        self.inner_index.clear();
        self.size = 0;
    }

    pub fn size(&self) -> usize {
        self.size
    }
}

impl Clone for PathStorage {
    fn clone(&self) -> Self {
        let mut result = Self::default();
        result.add_storage(self);
        result
    }
}

impl Serializer for PathStorage {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.bin_write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut paths = Self::default();
        paths.bin_read(stream)?;
        Ok(paths)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.bin_read(stream)
    }
}

fn parse_path_record(graph: &Graph, line: &str) -> io::Result<(Vec<EdgeId>, i32)> {
    let mut fields = line.split_ascii_whitespace();
    if fields.next() != Some("Weight:") {
        return Err(invalid_dump("missing path weight label"));
    }
    let weight = fields
        .next()
        .and_then(|field| field.parse::<i32>().ok())
        .ok_or_else(|| invalid_dump("invalid path weight"))?;
    if fields.next() != Some("length:") {
        return Err(invalid_dump("missing path length label"));
    }
    let length = fields
        .next()
        .and_then(|field| field.parse::<i32>().ok())
        .ok_or_else(|| invalid_dump("invalid path length"))?;
    let mut path = Vec::new();
    for _ in 0..length {
        let edge = fields
            .next()
            .and_then(|field| field.split_once('('))
            .and_then(|(id, size)| {
                size.strip_suffix(')')?.parse::<i32>().ok()?;
                id.parse::<u64>().ok().map(EdgeId::new)
            })
            .ok_or_else(|| invalid_dump("invalid path edge record"))?;
        if !graph.contains_edge(edge) {
            return Err(invalid_dump("path references an unknown graph edge"));
        }
        path.push(edge);
    }
    Ok((path, weight))
}

fn invalid_dump(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

#[derive(Default)]
pub struct LongReadContainer {
    data: Vec<PathStorage>,
}

impl LongReadContainer {
    pub fn new(count: usize) -> Self {
        let mut data = Vec::with_capacity(count);
        data.resize_with(count, PathStorage::default);
        Self { data }
    }

    pub fn size(&self) -> usize {
        self.data.len()
    }

    pub fn clear(&mut self) {
        for storage in &mut self.data {
            storage.clear();
        }
    }

    pub fn as_slice(&self) -> &[PathStorage] {
        &self.data
    }

    pub fn as_mut_slice(&mut self) -> &mut [PathStorage] {
        &mut self.data
    }
}

impl Index<usize> for LongReadContainer {
    type Output = PathStorage;

    fn index(&self, index: usize) -> &Self::Output {
        &self.data[index]
    }
}

impl IndexMut<usize> for LongReadContainer {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.data[index]
    }
}
