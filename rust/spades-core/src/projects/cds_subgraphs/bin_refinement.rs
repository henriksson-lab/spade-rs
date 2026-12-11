// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::io;
use std::path::Path;

use crate::common::alignment::{
    sequence_mapper::BasicSequenceMapper, sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::{
    components::{graph_component::GraphComponent, splitters::vertex_neighborhood},
    core::graph::{EdgeId, Graph, VertexId},
    dijkstra::neighbours_iterator::{
        ForwardNeighbourIteratorFactory, NeighbourIteratorFactory,
        UnorientedNeighbourIteratorFactory, VertexNeighbour,
    },
    graph_support::genomic_quality::EdgeQuality,
    handlers::edges_position_handler::EdgesPositionHandler,
};
use crate::common::io::reads::{
    file_read_flags::FileReadFlags,
    io_helper::{SingleStream, easy_stream},
    single_read::SingleRead,
};
use crate::common::math::xmath;
use crate::common::modules::simplification::superbubble_finder::SuperbubbleFinder;
use crate::common::pipeline::graph_pack::GraphPack;
use crate::common::visualization::visualization_utils::write_component;

pub type EdgeSet = BTreeSet<EdgeId>;
pub type VertexSet = BTreeSet<VertexId>;

pub fn count_median_coverage(
    graph: &Graph,
    mapper: &dyn SequenceMapper,
    stream: &mut SingleStream,
) -> io::Result<f64> {
    let mut coverage_lengths = Vec::new();
    let mut total = 0;
    let mut read = SingleRead::default();
    while !stream.eof() {
        stream.read(&mut read)?;
        for (edge, range) in &mapper.map_read(&read, false) {
            let length = range.mapped_range.size();
            coverage_lengths.push((graph.coverage(edge), length));
            total += length;
        }
    }
    coverage_lengths.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut sum = 0;
    for (coverage, length) in coverage_lengths {
        sum += length;
        if sum >= total / 2 {
            return Ok(coverage);
        }
    }
    Ok(0.0)
}

pub struct Dfs<'a, Factory> {
    graph: &'a Graph,
    edge_length_bound: usize,
    vertex_limit: usize,
    blocked: Option<&'a VertexSet>,
    neighbors: Vec<Box<dyn Iterator<Item = VertexNeighbour> + 'a>>,
    reached: VertexSet,
    border_sources: EdgeSet,
    border_sinks: EdgeSet,
    factory: std::marker::PhantomData<Factory>,
}

impl<'a, Factory: NeighbourIteratorFactory<Graph> + 'a> Dfs<'a, Factory> {
    pub fn new(
        graph: &'a Graph,
        edge: EdgeId,
        edge_length_bound: usize,
        vertex_limit: usize,
        blocked: Option<&'a VertexSet>,
    ) -> Self {
        let mut dfs = Self {
            graph,
            edge_length_bound,
            vertex_limit,
            blocked,
            neighbors: Vec::new(),
            reached: VertexSet::new(),
            border_sources: EdgeSet::new(),
            border_sinks: EdgeSet::new(),
            factory: std::marker::PhantomData,
        };
        let vertex = graph.edge_end(edge);
        if !blocked.is_some_and(|vertices| vertices.contains(&vertex)) {
            dfs.reached.insert(vertex);
            dfs.neighbors
                .push(Box::new(Factory::create_iterator(graph, vertex)));
            dfs.border_sources.insert(edge);
        }
        dfs
    }

    pub fn run(&mut self) -> bool {
        while let Some(neighbors) = self.neighbors.last_mut() {
            let Some(VertexNeighbour { vertex, edge }) = neighbors.next() else {
                self.neighbors.pop();
                continue;
            };
            if self.graph.incoming_edge_count(vertex) == 0 {
                self.border_sources.insert(edge);
                continue;
            }
            if self.graph.outgoing_edge_count(vertex) == 0 {
                self.border_sinks.insert(edge);
                continue;
            }
            if self.graph.edge_length(edge) >= self.edge_length_bound {
                if self.graph.edge_end(edge) == vertex {
                    self.border_sinks.insert(edge);
                }
                if self.graph.edge_start(edge) == vertex {
                    self.border_sources.insert(edge);
                }
                continue;
            }
            if !self
                .blocked
                .is_some_and(|blocked| blocked.contains(&vertex))
                && self.reached.insert(vertex)
            {
                if self.reached.len() > self.vertex_limit {
                    return false;
                }
                self.neighbors
                    .push(Box::new(Factory::create_iterator(self.graph, vertex)));
            }
        }
        true
    }

    pub fn border_sources(&self) -> &EdgeSet {
        &self.border_sources
    }

    pub fn border_sinks(&self) -> &EdgeSet {
        &self.border_sinks
    }

    pub fn reached(&self) -> &VertexSet {
        &self.reached
    }
}

fn rc_edges(graph: &Graph, edges: &EdgeSet) -> EdgeSet {
    edges
        .iter()
        .map(|&edge| graph.conjugate_edge(edge))
        .collect()
}

fn collect_bad_vertices_forward(
    graph: &Graph,
    annotated: &EdgeSet,
    bound: usize,
    sources: &EdgeSet,
) -> VertexSet {
    let mut bad = VertexSet::new();
    for &edge in sources {
        if !annotated.contains(&edge) {
            assert!(!annotated.contains(&graph.conjugate_edge(edge)));
            let mut dfs = Dfs::<ForwardNeighbourIteratorFactory>::new(
                graph,
                edge,
                bound,
                usize::MAX,
                Some(&bad),
            );
            dfs.run();
            let reached = std::mem::take(&mut dfs.reached);
            drop(dfs);
            bad.extend(reached);
        }
    }
    bad
}

fn collect_good_vertices_forward(
    graph: &Graph,
    annotated: &EdgeSet,
    bound: usize,
    sources: &EdgeSet,
    bad: &VertexSet,
) -> VertexSet {
    let mut good = VertexSet::new();
    for &edge in sources {
        if annotated.contains(&edge) {
            assert!(annotated.contains(&graph.conjugate_edge(edge)));
            let mut dfs = Dfs::<ForwardNeighbourIteratorFactory>::new(
                graph,
                edge,
                bound,
                usize::MAX,
                Some(bad),
            );
            dfs.run();
            good.extend(dfs.reached());
        }
    }
    good
}

pub struct BoundedRegionsExpander<'a> {
    graph: &'a Graph,
    annotated: &'a EdgeSet,
    bound: usize,
}

impl<'a> BoundedRegionsExpander<'a> {
    pub fn new(graph: &'a Graph, annotated: &'a EdgeSet, bound: usize) -> Self {
        assert!(
            annotated
                .iter()
                .all(|&edge| annotated.contains(&graph.conjugate_edge(edge)))
        );
        Self {
            graph,
            annotated,
            bound,
        }
    }

    fn process_component(
        &self,
        reached: &VertexSet,
        sources: &EdgeSet,
        sinks: &EdgeSet,
    ) -> EdgeSet {
        let good_from = |borders| {
            let bad = collect_bad_vertices_forward(self.graph, self.annotated, self.bound, borders);
            collect_good_vertices_forward(self.graph, self.annotated, self.bound, borders, &bad)
        };
        let good_sources = good_from(sources);
        let good_rc_sinks = good_from(&rc_edges(self.graph, sinks));
        let mut expanded = EdgeSet::new();
        for vertex in good_sources {
            for edge in self.graph.outgoing_edges(vertex) {
                let end = self.graph.edge_end(edge);
                if good_rc_sinks.contains(&self.graph.conjugate_vertex(end)) {
                    assert!(reached.contains(&vertex) && reached.contains(&end));
                    expanded.insert(edge);
                }
            }
        }
        expanded
    }

    pub fn run(&self) -> EdgeSet {
        let mut considered = EdgeSet::new();
        let mut expanded = EdgeSet::new();
        for &edge in self.annotated {
            if self.graph.edge_length(edge) >= self.bound && !considered.contains(&edge) {
                let mut dfs = Dfs::<UnorientedNeighbourIteratorFactory>::new(
                    self.graph,
                    edge,
                    self.bound,
                    usize::MAX,
                    None,
                );
                dfs.run();
                expanded.extend(self.process_component(
                    dfs.reached(),
                    dfs.border_sources(),
                    dfs.border_sinks(),
                ));
                considered.extend(dfs.border_sources());
                considered.extend(rc_edges(self.graph, dfs.border_sinks()));
            }
        }
        expanded
    }
}

fn extra_edges(graph: &Graph, expanded: &EdgeSet, annotated: &EdgeSet) -> EdgeSet {
    let mut extra = EdgeSet::new();
    for &edge in expanded {
        if !annotated.contains(&edge) && extra.insert(edge) {
            let conjugate = graph.conjugate_edge(edge);
            assert!(!annotated.contains(&conjugate));
            extra.insert(conjugate);
        }
    }
    extra
}

fn edge_color(edge: EdgeId, layers: &[(&EdgeSet, &str)]) -> String {
    let mut colors = Vec::with_capacity(layers.len());
    for &(edges, color) in layers {
        if edges.contains(&edge) && !colors.contains(&color) {
            colors.push(color);
        }
    }
    if colors.is_empty() {
        "black".to_owned()
    } else {
        colors.join(":")
    }
}

pub fn draw_component(
    graph: &Graph,
    vertices: &VertexSet,
    filename: &Path,
    annotated: &EdgeSet,
    to_expand: &EdgeSet,
    positions: Option<&EdgesPositionHandler>,
) -> io::Result<()> {
    let mut neighborhood = vertices.clone();
    for &vertex in vertices {
        for edge in graph.incident_edges(vertex) {
            neighborhood.insert(graph.edge_start(edge));
            neighborhood.insert(graph.edge_end(edge));
        }
    }
    let component = GraphComponent::from_vertices(graph, neighborhood, false, "");
    write_component(
        &component,
        filename,
        |edge| edge_color(edge, &[(annotated, "blue"), (to_expand, "red")]),
        positions,
    )
}

pub struct OnlyAnnotatedReachableExpander<'a> {
    graph: &'a Graph,
    annotated: &'a EdgeSet,
    bound: usize,
    coverage_lower: f64,
    coverage_upper: f64,
    pictures: Option<&'a Path>,
}

impl<'a> OnlyAnnotatedReachableExpander<'a> {
    pub fn new(
        graph: &'a Graph,
        annotated: &'a EdgeSet,
        bound: usize,
        coverage_lower: f64,
        coverage_upper: f64,
        pictures: Option<&'a Path>,
    ) -> Self {
        assert!(
            annotated
                .iter()
                .all(|&edge| annotated.contains(&graph.conjugate_edge(edge)))
        );
        Self {
            graph,
            annotated,
            bound,
            coverage_lower,
            coverage_upper,
            pictures,
        }
    }

    fn process_component(&self, sources: &EdgeSet) -> EdgeSet {
        let bad = collect_bad_vertices_forward(self.graph, self.annotated, self.bound, sources);
        let good =
            collect_good_vertices_forward(self.graph, self.annotated, self.bound, sources, &bad);
        good.into_iter()
            .flat_map(|vertex| self.graph.outgoing_edges(vertex))
            .filter(|&edge| {
                self.graph.edge_length(edge) < self.bound || {
                    let coverage = self.graph.coverage(edge);
                    !xmath::ls(coverage, self.coverage_lower)
                        && !xmath::gr(coverage, self.coverage_upper)
                }
            })
            .collect()
    }

    pub fn run(&self) -> io::Result<EdgeSet> {
        let mut considered = EdgeSet::new();
        let mut answer = EdgeSet::new();
        for &edge in self.annotated {
            if self.graph.edge_length(edge) >= self.bound && !considered.contains(&edge) {
                let mut dfs = Dfs::<UnorientedNeighbourIteratorFactory>::new(
                    self.graph, edge, self.bound, 500, None,
                );
                let in_limit = dfs.run();
                considered.extend(dfs.border_sources());
                if !in_limit {
                    continue;
                }
                let expanded = self.process_component(dfs.border_sources());
                let extra = extra_edges(self.graph, &expanded, self.annotated);
                if let Some(folder) = self.pictures.filter(|_| !extra.is_empty()) {
                    draw_component(
                        self.graph,
                        dfs.reached(),
                        &folder.join(format!("{}.dot", edge.int_id())),
                        self.annotated,
                        &extra,
                        None,
                    )?;
                }
                answer.extend(extra);
            }
        }
        Ok(answer)
    }
}

fn unambiguous_expand(graph: &Graph, mut vertex: VertexId) -> EdgeSet {
    let mut expanded = EdgeSet::new();
    loop {
        if graph.outgoing_edge_count(vertex) == 1 {
            let edge = graph.get_unique_outgoing_edge(vertex);
            if !expanded.insert(edge) {
                break;
            }
            vertex = graph.edge_end(edge);
            continue;
        }
        let mut finder = SuperbubbleFinder::new(graph, vertex, usize::MAX, usize::MAX);
        if !finder.find_superbubble() {
            break;
        }
        let bubble = finder.as_graph_component();
        if bubble.edges().is_subset(&expanded) {
            break;
        }
        expanded.extend(bubble.edge_iter());
        vertex = finder.end_vertex();
    }
    expanded
}

fn unambiguous_extensions(
    graph: &Graph,
    annotated: &EdgeSet,
    pictures: Option<&Path>,
) -> io::Result<EdgeSet> {
    let mut all_extra = EdgeSet::new();
    for &edge in annotated {
        let vertex = graph.edge_end(edge);
        let expanded = unambiguous_expand(graph, vertex);
        let extra = extra_edges(graph, &expanded, annotated);
        if let Some(folder) = pictures.filter(|_| !extra.is_empty()) {
            let component = GraphComponent::from_edges(graph, &expanded, false, "");
            draw_component(
                graph,
                component.vertices(),
                &folder.join(format!("{}.dot", vertex.int_id())),
                annotated,
                &extra,
                None,
            )?;
        }
        all_extra.extend(extra);
    }
    Ok(all_extra)
}

fn annotate_extra_edges_round(
    graph: &Graph,
    annotation: &EdgeQuality,
    coverage: f64,
    output: &Path,
) -> io::Result<()> {
    let annotated = annotation.positive_qual_edges();
    let unambiguous = output.join("unambig");
    let only_annotated = output.join("only_ann_reach");
    std::fs::create_dir_all(&unambiguous)?;
    std::fs::create_dir_all(&only_annotated)?;
    let mut expanded = unambiguous_extensions(graph, &annotated, Some(&unambiguous))?;
    expanded.extend(
        OnlyAnnotatedReachableExpander::new(
            graph,
            &annotated,
            2500,
            0.7 * coverage,
            1.3 * coverage,
            Some(&only_annotated),
        )
        .run()?,
    );
    let extra = extra_edges(graph, &expanded, &annotated);
    let lengths: Vec<_> = extra
        .iter()
        .copied()
        .filter(|&edge| edge <= graph.conjugate_edge(edge))
        .map(|edge| graph.edge_length(edge))
        .collect();
    eprintln!(
        "Extra edges: {}; of length {}",
        lengths.len(),
        lengths.into_iter().sum::<usize>()
    );
    for edge in extra {
        annotation.add_quality(graph, edge, 1000.0);
    }
    Ok(())
}

fn compare_annotations(
    pack: &GraphPack,
    annotation: &EdgeQuality,
    pictures: Option<&Path>,
) -> io::Result<()> {
    let graph = &pack.graph;
    let reference = pack.edge_quality.positive_qual_edges();
    let bins = annotation.positive_qual_edges();
    let mut total_length = 0;
    for &edge in &reference {
        if edge > graph.conjugate_edge(edge) || !annotation.is_zero_quality(graph, edge) {
            continue;
        }
        let length = graph.edge_length(edge);
        total_length += length;
        if length > 10000 {
            eprintln!(
                "Reference edge {} missing from annotation",
                graph.edge_str(edge)
            );
            if let Some(folder) = pictures {
                let marked = EdgeSet::from([edge]);
                let color = |edge| {
                    edge_color(
                        edge,
                        &[(&reference, "blue"), (&bins, "red"), (&marked, "green")],
                    )
                };
                for (vertex, side) in [(graph.edge_start(edge), "s"), (graph.edge_end(edge), "e")] {
                    let component = vertex_neighborhood(graph, vertex, 50, 5000);
                    let filename = folder.join(format!("edge_{}_{side}.dot", edge.int_id()));
                    write_component(&component, &filename, color, Some(&pack.edge_positions))?;
                }
            }
        }
    }
    eprintln!("Total missing length {total_length}");
    Ok(())
}

pub fn annotate_extra_edges(
    pack: &GraphPack,
    annotation: &EdgeQuality,
    coverage: f64,
    output: &Path,
) -> io::Result<()> {
    let reference_present = pack.is_attached(pack.edge_quality_handler());
    for _ in 0..3 {
        if reference_present {
            compare_annotations(pack, annotation, None)?;
        }
        annotate_extra_edges_round(&pack.graph, annotation, coverage, output)?;
    }
    if reference_present {
        let folder = output.join("unannotated_pics");
        std::fs::create_dir_all(&folder)?;
        compare_annotations(pack, annotation, Some(&folder))?;
    }
    Ok(())
}

pub fn annotate_edges(
    pack: &GraphPack,
    annotation: &EdgeQuality,
    bin_contigs: &Path,
) -> io::Result<f64> {
    let mut stream = easy_stream(bin_contigs, true, true, FileReadFlags::default())?;
    let mapper = BasicSequenceMapper::new(&pack.graph, &pack.edge_index, &pack.kmer_mapper, false);
    annotation.fill_from_reads(
        |read| {
            mapper
                .map_read(read, false)
                .iter()
                .map(|(edge, range)| (edge, range.mapped_range.size()))
                .collect::<Vec<_>>()
        },
        &mut stream,
    )?;
    stream.reset()?;
    let coverage = count_median_coverage(&pack.graph, &mapper, &mut stream)?;
    stream.close()?;
    Ok(coverage)
}
