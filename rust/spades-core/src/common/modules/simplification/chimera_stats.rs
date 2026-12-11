// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::core::coverage::CoverageIndex;
use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};
use crate::common::assembly_graph::graph_support::genomic_quality::EdgeQuality;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::MappingPath;

pub struct ChimericEdgeClassifier<'a> {
    graph: &'a PositionGraph,
    length_bound: usize,
    edge_quality: &'a EdgeQuality,
    real_edges_mode: bool,
}

impl<'a> ChimericEdgeClassifier<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        length_bound: usize,
        edge_quality: &'a EdgeQuality,
        real_edges_mode: bool,
    ) -> Self {
        Self {
            graph,
            length_bound,
            edge_quality,
            real_edges_mode,
        }
    }

    fn filter_not_equal(edges: impl Iterator<Item = EdgeId>, edge: EdgeId) -> Vec<EdgeId> {
        edges.filter(|&other| other != edge).collect()
    }

    fn topology_and_qual_check_edges(&self, edges: &[EdgeId]) -> bool {
        let &[edge] = edges else {
            return false;
        };
        self.edge_quality.is_positive_quality(self.graph, edge)
    }

    fn topology_and_qual_check_vertex(&self, vertex: VertexId, edge: EdgeId) -> bool {
        self.topology_and_qual_check_edges(&Self::filter_not_equal(
            self.graph.outgoing_edges(vertex),
            edge,
        )) && self.topology_and_qual_check_edges(&Self::filter_not_equal(
            self.graph.incoming_edges(vertex),
            edge,
        ))
    }

    fn topology_and_qual_check(&self, edge: EdgeId) -> bool {
        self.topology_and_qual_check_vertex(self.graph.edge_start(edge), edge)
            && self.topology_and_qual_check_vertex(self.graph.edge_end(edge), edge)
    }

    pub fn is_trivial_chimeric(&self, edge: EdgeId) -> bool {
        let correct_quality = if self.real_edges_mode {
            self.edge_quality.is_positive_quality(self.graph, edge)
        } else {
            self.edge_quality.is_zero_quality(self.graph, edge)
        };
        correct_quality
            && self.graph.edge_length(edge) <= self.length_bound
            && self.topology_and_qual_check(edge)
    }
}

pub struct InterstrandAnalyzer<'a> {
    graph: &'a PositionGraph,
    distance_bound: usize,
    genome_path: MappingPath<EdgeId>,
}

impl<'a> InterstrandAnalyzer<'a> {
    pub const NOT_FOUND: usize = usize::MAX;

    pub fn new(
        graph: &'a PositionGraph,
        distance_bound: usize,
        genome_path: MappingPath<EdgeId>,
    ) -> Self {
        Self {
            graph,
            distance_bound,
            genome_path,
        }
    }

    fn relax(current: &mut usize, candidate: usize) -> bool {
        if candidate < *current {
            *current = candidate;
            true
        } else {
            false
        }
    }

    fn genomic_distance(&self, position: usize, edge: EdgeId, distance_bound: usize) -> usize {
        let end = self.genome_path.mapping_at(position).initial_range.end_pos;
        for i in position + 1..self.genome_path.size() {
            let start = self.genome_path.mapping_at(i).initial_range.start_pos;
            let gap = start.wrapping_sub(end) as i32;
            assert!(gap >= 0);
            let gap = gap as usize;
            if gap > distance_bound {
                return Self::NOT_FOUND;
            }
            if self.genome_path.edge_at(i) == edge {
                return gap;
            }
        }
        Self::NOT_FOUND
    }

    fn shortest_genomic_distance(
        &self,
        first: EdgeId,
        second: EdgeId,
        distance_bound: usize,
    ) -> usize {
        let mut best = Self::NOT_FOUND;
        for i in 0..self.genome_path.size() {
            if self.genome_path.edge_at(i) == first {
                Self::relax(&mut best, self.genomic_distance(i, second, distance_bound));
            }
        }
        best
    }

    fn inner_interstrand_distance(&self, edge: EdgeId) -> usize {
        let first = self
            .graph
            .get_unique_incoming_edge(self.graph.edge_start(edge));
        let second = self
            .graph
            .get_unique_outgoing_edge(self.graph.edge_end(edge));
        let length = self.graph.edge_length(second);
        if length > self.distance_bound {
            return Self::NOT_FOUND;
        }
        let mut answer = Self::NOT_FOUND;
        let bound = self.distance_bound - length;
        Self::relax(
            &mut answer,
            self.shortest_genomic_distance(first, self.graph.conjugate_edge(second), bound),
        );
        Self::relax(
            &mut answer,
            self.shortest_genomic_distance(second, self.graph.conjugate_edge(first), bound),
        );
        answer.wrapping_add(length)
    }

    pub fn interstrand_distance(&self, edge: EdgeId) -> usize {
        let mut answer = Self::NOT_FOUND;
        Self::relax(&mut answer, self.inner_interstrand_distance(edge));
        Self::relax(
            &mut answer,
            self.inner_interstrand_distance(self.graph.conjugate_edge(edge)),
        );
        if answer <= self.distance_bound {
            answer
        } else {
            Self::NOT_FOUND
        }
    }
}

pub struct ChimericEdgeStats<'a> {
    graph: &'a PositionGraph,
    classifier: &'a ChimericEdgeClassifier<'a>,
    analyzer: &'a InterstrandAnalyzer<'a>,
}

impl<'a> ChimericEdgeStats<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        classifier: &'a ChimericEdgeClassifier<'a>,
        analyzer: &'a InterstrandAnalyzer<'a>,
    ) -> Self {
        Self {
            graph,
            classifier,
            analyzer,
        }
    }

    fn head(&self) -> &'static str {
        "int_id\tlength\tcoverage\tinterstrand_dist\n"
    }

    fn report_chimera(&self, edge: EdgeId, interstrand_distance: usize) -> String {
        let span = if interstrand_distance == InterstrandAnalyzer::NOT_FOUND {
            String::from("-1")
        } else {
            interstrand_distance.to_string()
        };
        format!(
            "{}\t{}\t{}\t{span}\n",
            edge.int_id(),
            self.graph.edge_length(edge),
            format_coverage(CoverageIndex.coverage(self.graph, edge)),
        )
    }

    fn write_stats(
        &self,
        output: &mut impl Write,
        heading: &str,
        report: impl Fn(EdgeId, usize) -> String,
    ) -> io::Result<()> {
        writeln!(output, "{heading}")?;
        for edge in self.graph.canonical_edges() {
            if self.classifier.is_trivial_chimeric(edge) {
                writeln!(
                    output,
                    "{}",
                    report(edge, self.analyzer.interstrand_distance(edge))
                )?;
            }
        }
        Ok(())
    }

    pub fn run(&self, output: &mut impl Write) -> io::Result<()> {
        self.write_stats(output, self.head(), |edge, distance| {
            self.report_chimera(edge, distance)
        })
    }
}

pub struct ChimeraRelativeCoverageStats<'a, F> {
    base: ChimericEdgeStats<'a>,
    local_coverage: F,
}

impl<'a, F: Fn(EdgeId, VertexId) -> f64> ChimeraRelativeCoverageStats<'a, F> {
    pub fn new(
        graph: &'a PositionGraph,
        classifier: &'a ChimericEdgeClassifier<'a>,
        analyzer: &'a InterstrandAnalyzer<'a>,
        local_coverage: F,
    ) -> Self {
        Self {
            base: ChimericEdgeStats::new(graph, classifier, analyzer),
            local_coverage,
        }
    }

    fn relative_coverage(&self, vertex: VertexId, base_edge: EdgeId) -> f64 {
        let graph = self.base.graph;
        let max_on_side = |edges: Vec<EdgeId>| {
            edges
                .into_iter()
                .map(|edge| (self.local_coverage)(edge, vertex))
                .fold(0.0, f64::max)
        };
        max_on_side(graph.outgoing_edges(vertex).collect())
            .min(max_on_side(graph.incoming_edges(vertex).collect()))
            / (self.local_coverage)(base_edge, vertex)
    }

    fn head(&self) -> String {
        format!("{}\tmin_rel_cov\tmax_rel_cov", self.base.head())
    }

    fn report_chimera(&self, edge: EdgeId, interstrand_distance: usize) -> String {
        let start = self.relative_coverage(self.base.graph.edge_start(edge), edge);
        let end = self.relative_coverage(self.base.graph.edge_end(edge), edge);
        format!(
            "{}\t{}\t{}",
            self.base.report_chimera(edge, interstrand_distance),
            format_coverage(if end < start { end } else { start }),
            format_coverage(if start < end { end } else { start }),
        )
    }

    pub fn run(&self, output: &mut impl Write) -> io::Result<()> {
        self.base
            .write_stats(output, &self.head(), |edge, distance| {
                self.report_chimera(edge, distance)
            })
    }
}

fn format_coverage(value: f64) -> String {
    if !value.is_finite() {
        return value.to_string().to_ascii_lowercase();
    }
    let scientific = format!("{value:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("scientific coverage");
    let exponent: i32 = exponent.parse().expect("coverage exponent");
    if !(-4..6).contains(&exponent) {
        let digits = mantissa.trim_end_matches('0').trim_end_matches('.');
        return format!("{digits}e{exponent:+03}");
    }
    let decimals = (5 - exponent) as usize;
    let fixed = format!("{value:.decimals$}");
    if decimals == 0 {
        fixed
    } else {
        fixed.trim_end_matches('0').trim_end_matches('.').to_owned()
    }
}
