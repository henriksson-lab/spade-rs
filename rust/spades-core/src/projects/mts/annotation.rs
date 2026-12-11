// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::common::alignment::{
    sequence_mapper::BasicSequenceMapper, sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::io::reads::{
    io_helper::SingleStream, orientation::ReverseComplement, single_read::SingleRead,
};
use crate::common::math::xmath;
use crate::common::pipeline::{graph_pack::GraphPack, sequence_mapper_gp_api::mapper_instance};

use super::formats::{BinId, BinSet, Bins, ContigAnnotation, ContigId, get_id};

pub struct AnnotationStream {
    input: BufReader<File>,
    line: String,
}

impl AnnotationStream {
    pub fn new(path: &Path) -> io::Result<Self> {
        Ok(Self {
            input: BufReader::new(File::open(path)?),
            line: String::new(),
        })
    }

    fn parse(line: &str) -> ContigAnnotation {
        let mut tokens = line.split_whitespace();
        let contig = tokens.next().unwrap_or_default().to_owned();
        (contig, tokens.map(str::to_owned).collect())
    }

    pub fn read(&mut self) -> io::Result<Option<ContigAnnotation>> {
        self.line.clear();
        if self.input.read_line(&mut self.line)? == 0 {
            return Ok(None);
        }
        Ok(Some(Self::parse(&self.line)))
    }
}

pub struct AnnotationOutStream {
    output: BufWriter<File>,
}

impl AnnotationOutStream {
    pub fn new(path: &Path) -> io::Result<Self> {
        Ok(Self {
            output: BufWriter::new(File::create(path)?),
        })
    }

    pub fn write(&mut self, annotation: &ContigAnnotation) -> io::Result<()> {
        write!(self.output, "{}", annotation.0)?;
        for (i, bin) in annotation.1.iter().enumerate() {
            let delimiter = if i == 0 { "\t" } else { " " };
            write!(self.output, "{delimiter}{bin}")?;
        }
        writeln!(self.output)
    }

    pub fn close(mut self) -> io::Result<()> {
        self.output.flush()
    }
}

pub struct EdgeAnnotation {
    bins_of_interest: BinSet,
    annotations: BTreeMap<EdgeId, BinSet>,
}

impl EdgeAnnotation {
    pub fn new(bins_of_interest: BinSet) -> Self {
        Self {
            bins_of_interest,
            annotations: BTreeMap::new(),
        }
    }

    pub fn stick_annotation(&mut self, graph: &Graph, edge: EdgeId, bins: &BinSet) {
        self.annotations
            .entry(edge)
            .or_default()
            .extend(bins.iter().cloned());
        self.annotations
            .entry(graph.conjugate_edge(edge))
            .or_default()
            .extend(bins.iter().cloned());
    }

    pub fn stick_annotation_to_edges(
        &mut self,
        graph: &Graph,
        edges: &BTreeSet<EdgeId>,
        bin: &str,
    ) {
        for &edge in edges {
            self.annotations
                .entry(edge)
                .or_default()
                .insert(bin.to_owned());
            self.annotations
                .entry(graph.conjugate_edge(edge))
                .or_default()
                .insert(bin.to_owned());
        }
    }

    pub fn annotation(&self, edge: EdgeId) -> impl Iterator<Item = &BinId> {
        self.annotations.get(&edge).into_iter().flatten()
    }

    pub fn relevant_bins(&self, path: &[EdgeId]) -> BinSet {
        path.iter()
            .flat_map(|&edge| self.annotation(edge).cloned())
            .collect()
    }

    pub fn edges_of_bin(&self, graph: &Graph, bin: &str, min_length: usize) -> BTreeSet<EdgeId> {
        self.annotations
            .iter()
            .filter_map(|(&edge, bins)| {
                (bins.contains(bin) && graph.edge_length(edge) > min_length).then_some(edge)
            })
            .collect()
    }

    pub fn size(&self) -> usize {
        self.annotations.len()
    }

    pub fn interesting_bins(&self) -> &BinSet {
        &self.bins_of_interest
    }
}

type AnnotationMap = BTreeMap<ContigId, BinSet>;
type ColoringLengths = BTreeMap<BinId, usize>;
type ColoringMap = BTreeMap<EdgeId, ColoringLengths>;

pub struct AnnotationFiller<'a> {
    graph: &'a Graph,
    interesting_bins: BinSet,
    mapper: BasicSequenceMapper<'a>,
}

impl<'a> AnnotationFiller<'a> {
    pub fn new(pack: &'a GraphPack, interesting_bins: &[BinId]) -> Self {
        Self {
            graph: &pack.graph,
            interesting_bins: interesting_bins.iter().cloned().collect(),
            mapper: mapper_instance(pack),
        }
    }

    pub fn edges_of_contig(&self, contig: &SingleRead) -> Vec<EdgeId> {
        self.mapper.map_read(contig, false).simple_path().to_vec()
    }

    fn filter_interesting(&self, bins: Bins) -> impl Iterator<Item = BinId> {
        bins.into_iter()
            .filter(|bin| self.interesting_bins.is_empty() || self.interesting_bins.contains(bin))
    }

    fn load_annotation(&self, stream: &mut AnnotationStream) -> io::Result<AnnotationMap> {
        let mut annotations = AnnotationMap::new();
        while let Some((id, bins)) = stream.read()? {
            for bin in self.filter_interesting(bins) {
                annotations.entry(id.clone()).or_default().insert(bin);
            }
        }
        Ok(annotations)
    }

    fn process_split(&self, split: &SingleRead, bins: &BinSet, coloring: &mut ColoringMap) {
        let mapping = self.mapper.map_read(split, false);
        for (edge, range) in &mapping {
            let lengths = coloring.entry(edge).or_default();
            for bin in bins {
                *lengths.entry(bin.clone()).or_default() += range.mapped_range.size();
            }
        }
    }

    fn fill_color_info(
        &self,
        stream: &mut SingleStream,
        split_annotations: &AnnotationMap,
    ) -> io::Result<ColoringMap> {
        let mut coloring = ColoringMap::new();
        let mut split = SingleRead::default();
        while !stream.eof() {
            stream.read(&mut split)?;
            if let Some(bins) = split_annotations.get(&get_id(&split)) {
                self.process_split(&split, bins, &mut coloring);
                self.process_split(&split.reverse_complement(), bins, &mut coloring);
            }
        }
        Ok(coloring)
    }

    fn is_spurious(colored_length: usize, full_length: usize) -> bool {
        xmath::ls(colored_length as f64 / full_length as f64, 0.3)
    }

    fn filter_spurious_info(&self, coloring: &mut ColoringMap) {
        for (&edge, lengths) in coloring {
            let full_length = self.graph.edge_length(edge);
            lengths.retain(|_, length| !Self::is_spurious(*length, full_length));
        }
    }

    fn gather_all_bins(coloring: &ColoringMap) -> BinSet {
        coloring
            .values()
            .flat_map(|lengths| lengths.keys().cloned())
            .collect()
    }

    fn determine_bins(&self, path: &[EdgeId], coloring: &ColoringMap) -> BinSet {
        let mut lengths = ColoringLengths::new();
        let mut total_length = 0;
        for &edge in path {
            let length = self.graph.edge_length(edge);
            total_length += length;
            if let Some(edge_colors) = coloring.get(&edge) {
                for bin in edge_colors.keys() {
                    *lengths.entry(bin.clone()).or_default() += length;
                }
            }
        }
        lengths
            .into_iter()
            .filter_map(|(bin, length)| (!Self::is_spurious(length, total_length)).then_some(bin))
            .collect()
    }

    pub fn fill(
        &self,
        contigs: &mut SingleStream,
        splits: &mut SingleStream,
        split_annotations: &mut AnnotationStream,
    ) -> io::Result<EdgeAnnotation> {
        let split_annotations = self.load_annotation(split_annotations)?;
        let mut coloring = self.fill_color_info(splits, &split_annotations)?;
        self.filter_spurious_info(&mut coloring);
        let bins = if self.interesting_bins.is_empty() {
            Self::gather_all_bins(&coloring)
        } else {
            self.interesting_bins.clone()
        };
        let mut annotations = EdgeAnnotation::new(bins);
        let mut contig = SingleRead::default();
        while !contigs.eof() {
            contigs.read(&mut contig)?;
            let raw_path = self.mapper.map_read(&contig, false);
            let path: Vec<_> = raw_path
                .iter()
                .filter_map(|(edge, range)| {
                    xmath::ge(
                        range.mapped_range.size() as f64 / self.graph.edge_length(edge) as f64,
                        0.9,
                    )
                    .then_some(edge)
                })
                .collect();
            let bins = self.determine_bins(&path, &coloring);
            for edge in path {
                annotations.stick_annotation(self.graph, edge, &bins);
            }
        }
        Ok(annotations)
    }
}
