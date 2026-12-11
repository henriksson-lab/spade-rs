// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::io::format_general_float;

pub trait AbstractStatCounter {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()>;
}

#[derive(Default)]
pub struct StatList<'a> {
    to_count: Vec<Box<dyn AbstractStatCounter + 'a>>,
}

impl<'a> StatList<'a> {
    pub fn new(to_count: Vec<Box<dyn AbstractStatCounter + 'a>>) -> Self {
        Self { to_count }
    }

    pub fn add_stat(&mut self, new_stat: Box<dyn AbstractStatCounter + 'a>) {
        self.to_count.push(new_stat);
    }

    pub fn stats(&self) -> &[Box<dyn AbstractStatCounter + 'a>] {
        &self.to_count
    }

    pub fn delete_stats(&mut self) {
        self.to_count.clear();
    }
}

impl AbstractStatCounter for StatList<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        for stat in &mut self.to_count {
            stat.count(log)?;
        }
        Ok(())
    }
}

pub struct VertexEdgeStat<'a> {
    graph: &'a Graph,
}

impl<'a> VertexEdgeStat<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self { graph }
    }

    pub fn vertices(&self) -> usize {
        self.graph.size()
    }

    pub fn edges(&self) -> usize {
        self.graph.edges().count()
    }

    pub fn edge_length(&self) -> usize {
        self.graph
            .edges()
            .filter(|&edge| self.graph.coverage(edge) > 30.0)
            .map(|edge| self.graph.edge_length(edge))
            .fold(0, usize::wrapping_add)
    }
}

impl AbstractStatCounter for VertexEdgeStat<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        writeln!(
            log,
            "Vertex count={}; Edge count={}",
            self.vertices(),
            self.edges()
        )?;
        writeln!(log, "sum length of edges {}", self.edge_length())
    }
}

pub struct BlackEdgesStat<'a> {
    graph: &'a Graph,
    path1: &'a [EdgeId],
    path2: &'a [EdgeId],
    reference_len: usize,
}

impl<'a> BlackEdgesStat<'a> {
    pub fn new(
        graph: &'a Graph,
        path1: &'a [EdgeId],
        path2: &'a [EdgeId],
        reference_len: usize,
    ) -> Self {
        Self {
            graph,
            path1,
            path2,
            reference_len,
        }
    }
}

impl AbstractStatCounter for BlackEdgesStat<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        let colored_edges: BTreeSet<_> = self.path1.iter().chain(self.path2).copied().collect();
        let mut black_count = 0;
        let mut edge_count = 0;
        let mut sum_length = 0_usize;
        for edge in self.graph.edges() {
            edge_count += 1;
            if !colored_edges.contains(&edge) {
                black_count += 1;
                sum_length = sum_length.wrapping_add(self.graph.edge_length(edge));
            }
        }
        if edge_count == 0 {
            return writeln!(
                log,
                "Error edges count: {black_count} which is 0% of all edges"
            );
        }

        let percent = format_general_float(100.0 * black_count as f64 / edge_count as f64);
        writeln!(
            log,
            "Error edges count: {black_count} which is {percent}% of all edges"
        )?;
        writeln!(
            log,
            "Total length of all black edges: {sum_length}. While double genome length is {}",
            self.reference_len.wrapping_mul(2)
        )
    }
}

pub struct NStat<'a> {
    graph: &'a Graph,
    path: &'a [EdgeId],
    percent: usize,
}

impl<'a> NStat<'a> {
    /// The upstream default percentile is 50.
    pub fn new(graph: &'a Graph, path: &'a [EdgeId], percent: usize) -> Self {
        Self {
            graph,
            path,
            percent,
        }
    }
}

impl AbstractStatCounter for NStat<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        let mut lengths: Vec<_> = self
            .path
            .iter()
            .map(|&edge| self.graph.edge_length(edge))
            .collect();
        let sum_all = lengths.iter().copied().fold(0, usize::wrapping_add);
        lengths.sort_unstable();
        let target = self.percent as f64 * 0.01 * sum_all as f64;
        let mut sum = 0_usize;
        let mut current = lengths.len();
        while current > 0 && (sum as f64) < target {
            current -= 1;
            sum = sum.wrapping_add(lengths[current]);
        }
        if let Some(length) = lengths.get(current) {
            writeln!(log, "N{}: {length}", self.percent)?;
        }
        Ok(())
    }
}

pub struct IsolatedEdgesStat<'a> {
    graph: &'a Graph,
    black_edges: BTreeSet<EdgeId>,
    output_dir: &'a Path,
    lengths: Vec<usize>,
}

impl<'a> IsolatedEdgesStat<'a> {
    pub fn new(graph: &'a Graph, path1: &[EdgeId], path2: &[EdgeId], output_dir: &'a Path) -> Self {
        let mut black_edges: BTreeSet<_> = graph.edges().collect();
        for edge in path1.iter().chain(path2) {
            black_edges.remove(edge);
        }
        Self {
            graph,
            black_edges,
            output_dir,
            lengths: Vec::new(),
        }
    }

    pub fn write_lengths(&mut self, folder_name: &Path, file_name: &Path) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(folder_name.join(file_name))?);
        self.write_lengths_to(&mut writer)?;
        writer.flush()
    }

    pub fn write_lengths_to(&mut self, writer: &mut dyn Write) -> io::Result<()> {
        self.lengths.sort_unstable();
        for length in &self.lengths {
            writeln!(writer, "{length}")?;
        }
        Ok(())
    }
}

impl AbstractStatCounter for IsolatedEdgesStat<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        self.lengths.clear();
        for edge in self.graph.edges() {
            if self.graph.is_dead_end(self.graph.edge_end(edge))
                && self.graph.is_dead_start(self.graph.edge_start(edge))
                && !self.black_edges.contains(&edge)
            {
                self.lengths.push(self.graph.edge_length(edge));
            }
        }
        writeln!(log, "Isolated not black edges: {}", self.lengths.len())?;
        self.write_lengths(self.output_dir, Path::new("isolated_edges.txt"))
    }
}

pub struct SelfComplementStat<'a> {
    graph: &'a Graph,
}

impl<'a> SelfComplementStat<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self { graph }
    }
}

impl AbstractStatCounter for SelfComplementStat<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        let count = self
            .graph
            .edges()
            .filter(|&edge| self.graph.conjugate_edge(edge) == edge)
            .count();
        writeln!(log, "Self-complement count={count}")
    }
}
