// All rights reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    collections::{BTreeSet, HashMap, HashSet},
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    sync::{Arc, RwLock},
};

use crate::common::assembly_graph::{
    core::{
        graph::{EdgeId, Graph, VertexId},
        graph_iterators::SmartContainer,
        observable_graph::HandlerId,
    },
    graph_support::{
        basic_edge_conditions::{EdgeCondition, LengthUpperBound},
        contig_output::{output_edge_sequences, output_edges_by_id},
        coverage_uniformity_analyzer::CoverageUniformityAnalyzer,
        edge_removal::{EdgeRemovalHandler, remove_isolated_or_compress},
        graph_processing_algorithm::EdgeRemovingAlgorithm,
    },
    handlers::{edges_position_handler::EdgesPositionHandler, used_edge_handler::UsedEdgeHandler},
    index::edge_position_index::PositionGraph,
    paths::{bidirectional_path::BidirectionalPath, bidirectional_path_container::PathContainer},
};
use crate::common::configs::config_common::InfoTree;
use crate::common::io::format_general_float;
use crate::common::math::xmath;
use crate::common::paired_info::paired_info::{PairedInfoIndex, PairedInfoIndexHandler};
use crate::common::pipeline::{
    graph_pack::GraphPack, graph_pack_helpers::ensure_index,
    sequence_mapper_gp_api::mapper_instance,
};
use crate::common::sequence::sequence_tools::reverse_complement;
use crate::common::visualization::position_filler::PosFiller;

use super::simplification::tip_clipper::{DeadEndCondition, IsAllowedCondition};

#[derive(Clone, Debug)]
pub struct PlasmidConfig {
    pub long_edge_length: usize,
    pub edge_length_for_median: usize,
    pub relative_coverage: f64,
    pub small_component_size: usize,
    pub small_component_relative_coverage: f64,
    pub min_component_length: usize,
    pub min_isolated_length: usize,
    pub reference_removal: Option<String>,
    pub iterative_coverage_elimination: bool,
    pub additive_step: usize,
    pub relative_step: f64,
    pub max_length: usize,
    pub output_linear: bool,
    pub min_circular_length: usize,
    pub min_linear_length: usize,
}

impl PlasmidConfig {
    pub fn from_info(tree: &InfoTree) -> io::Result<Self> {
        Ok(Self {
            long_edge_length: tree.get("long_edge_length")?,
            edge_length_for_median: tree.get("edge_length_for_median")?,
            relative_coverage: tree.get("relative_coverage")?,
            small_component_size: tree.get("small_component_size")?,
            small_component_relative_coverage: tree.get("small_component_relative_coverage")?,
            min_component_length: tree.get("min_component_length")?,
            min_isolated_length: tree.get("min_isolated_length")?,
            reference_removal: tree
                .get_optional::<String>("reference_removal")?
                .filter(|value| !value.is_empty() && value != "N/A"),
            iterative_coverage_elimination: tree.get("iterative_coverage_elimination")?,
            additive_step: tree.get("additive_step")?,
            relative_step: tree.get("relative_step")?,
            max_length: tree.get("max_length")?,
            output_linear: tree.get("output_linear")?,
            min_circular_length: tree.get("min_circular_length")?,
            min_linear_length: tree.get("min_linear_length")?,
        })
    }

    pub fn load(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Option<Self>> {
        let mut config = None;
        for tree in std::iter::once(base).chain(overlays) {
            if let Some(plasmid) = tree.child("plasmid") {
                config = Some(Self::from_info(plasmid)?);
            }
        }
        Ok(config)
    }
}

type SmartVertexSet = SmartContainer<HashSet<VertexId>, VertexId>;

#[derive(Default)]
struct Components {
    edge_lengths: HashMap<EdgeId, usize>,
    vertex_lengths: HashMap<VertexId, usize>,
    deadends_count: HashMap<EdgeId, usize>,
    list: Vec<Vec<EdgeId>>,
}

impl Components {
    fn calculate_component_size(&mut self, edge: EdgeId, graph: &Graph) -> usize {
        let mut used = BTreeSet::new();
        let mut pending = vec![edge];
        let mut deadend_count = 0;
        let mut length = 0;
        while let Some(edge) = pending.pop() {
            if !used.insert(edge) {
                continue;
            }

            length += graph.edge_length(edge);
            let start = graph.edge_start(edge);
            let end = graph.edge_end(edge);
            deadend_count +=
                usize::from(graph.is_dead_start(start)) + usize::from(graph.is_dead_end(end));

            let reverse = graph.conjugate_edge(edge);
            pending.extend(
                std::iter::once(reverse)
                    .chain(graph.incident_edges(start))
                    .chain(graph.incident_edges(end))
                    .filter(|neighbor| !used.contains(neighbor)),
            );
        }

        for &edge in &used {
            self.edge_lengths.insert(edge, length);
            self.vertex_lengths.insert(graph.edge_start(edge), length);
            self.vertex_lengths.insert(graph.edge_end(edge), length);
            self.deadends_count.insert(edge, deadend_count);
        }
        self.list.push(used.into_iter().collect());
        length
    }

    fn fill(&mut self, graph: &Graph, canonical_only: bool) {
        for edge in graph.edges() {
            if (!canonical_only || edge <= graph.conjugate_edge(edge))
                && !self.edge_lengths.contains_key(&edge)
            {
                self.calculate_component_size(edge, graph);
            }
        }
    }
}

pub struct ChromosomeRemover<'a> {
    pack: &'a mut GraphPack,
    ext_limit: usize,
    config: &'a PlasmidConfig,
    output_dir: &'a Path,
    chromosome_coverage: f64,
    components: Components,
}

impl<'a> ChromosomeRemover<'a> {
    const MAX_ITERATION_COUNT: usize = 30;

    pub fn new(
        pack: &'a mut GraphPack,
        ext_limit: usize,
        config: &'a PlasmidConfig,
        output_dir: &'a Path,
    ) -> Self {
        Self {
            pack,
            ext_limit,
            config,
            output_dir,
            chromosome_coverage: ext_limit as f64,
            components: Components::default(),
        }
    }

    fn compress_all(graph: &mut Graph) {
        let iterator = graph.smart_vertex_begin(false);
        while let Some(vertex) = iterator.current() {
            remove_isolated_or_compress(graph, vertex);
            iterator.advance();
        }
        graph.remove_action_handler(iterator.handler_id());
    }

    fn fill_forbidden_set(graph: &Graph) -> HashSet<VertexId> {
        graph
            .vertices()
            .filter(|&vertex| graph.is_dead_start(vertex) || graph.is_dead_end(vertex))
            .collect()
    }

    fn remove_long_genomic_edges(
        &mut self,
        long_edge_bound: usize,
        coverage_limits: f64,
        external_chromosome_coverage: f64,
    ) -> f64 {
        eprintln!("Removing of long chromosomal edges started");
        let graph = &mut self.pack.graph;
        let coverage_analyzer = CoverageUniformityAnalyzer::new(graph, long_edge_bound);
        let total_len = coverage_analyzer.total_long_edge_length();
        if total_len == 0 {
            if external_chromosome_coverage < 1.0 {
                eprintln!("Plasmid detection failed, not enough long edges");
            } else {
                eprintln!("All long edges deleted, stopping detection");
            }
            return 0.0;
        }

        let median = if external_chromosome_coverage < 1.0 {
            let median = coverage_analyzer.count_median_coverage();
            let fraction = coverage_analyzer.uniformity_fraction(coverage_limits, median);
            if xmath::gr(0.8, fraction) {
                eprintln!(
                    "More than 20% of long edges have coverage significantly different from median (total {} of {} bases).",
                    ((1.0 - fraction) * 0.5 * total_len as f64) as usize,
                    total_len / 2,
                );
                eprintln!(
                    "Uneven read coverage or contamination can make plasmidSPAdes results unreliable."
                );
                eprintln!(
                    "plasmidSPAdes will continue. Large plasmids can also cause uneven coverage."
                );
            } else {
                eprintln!(
                    "{}% of bases from long edges have coverage significantly different from median",
                    ((1.0 - fraction) * 100.0) as usize
                );
            }
            self.components.fill(graph, false);
            eprintln!("Connected components calculated");
            median
        } else {
            external_chromosome_coverage
        };

        let iterator = graph.smart_edge_begin(false);
        let mut deleted = 0;
        while let Some(edge) = iterator.current() {
            let coverage = graph.coverage(edge);
            if graph.edge_length(edge) > long_edge_bound
                && coverage < median * (1.0 + coverage_limits)
                && coverage > median * (1.0 - coverage_limits)
            {
                let is_small_closed_component = self
                    .components
                    .edge_lengths
                    .get(&edge)
                    .is_some_and(|&length| {
                        length < 300_000 && self.components.deadends_count[&edge] == 0
                    });
                if !is_small_closed_component {
                    graph.delete_edge(edge);
                    deleted += 1;
                }
            }
            iterator.advance();
        }
        graph.remove_action_handler(iterator.handler_id());
        eprintln!("Deleted {deleted} long edges");
        Self::compress_all(graph);
        median
    }

    fn coverage_filter(&mut self, coverage_cutoff: f64) {
        let graph = &mut self.pack.graph;
        let iterator = graph.smart_edge_begin(true);
        let mut deleted = 0;
        while let Some(edge) = iterator.current() {
            if graph.edge_end(edge) != graph.edge_start(edge)
                && !xmath::ge(graph.coverage(edge), coverage_cutoff)
            {
                graph.delete_edge(edge);
                deleted += 1;
            }
            iterator.advance();
        }
        graph.remove_action_handler(iterator.handler_id());
        eprintln!("With coverage cutoff {coverage_cutoff} removed {deleted} edges");
        Self::compress_all(graph);
    }

    fn plasmid_simplify(
        &mut self,
        long_edge_bound: usize,
        forbidden: &SmartVertexSet,
        mut removal_handler: Option<&mut EdgeRemovalHandler<'_>>,
    ) -> io::Result<()> {
        eprintln!("Blocked vertices: {}", forbidden.lock().len());
        for _ in 0..10 {
            let allowed = IsAllowedCondition::new(&forbidden.lock());
            let length = LengthUpperBound::new(long_edge_bound);
            let remove = |graph: &PositionGraph, edge| {
                DeadEndCondition.check(graph, edge)
                    && length.check(graph, edge)
                    && allowed.check(graph, edge)
            };
            EdgeRemovingAlgorithm::new(remove, true).run(
                &mut self.pack.graph,
                |_, edge| edge,
                |_: &PositionGraph, _: EdgeId| true,
                removal_handler.as_deref_mut(),
            );
        }
        ensure_index(self.pack)
    }

    pub fn reference_based_remove_chromosomal(&mut self) -> io::Result<()> {
        ensure_index(self.pack)?;
        let positions = EdgesPositionHandler::new(0, 0);
        let filler = PosFiller::new(mapper_instance(self.pack), &positions);
        for chromosome in self.pack.genome.get_chromosomes() {
            let name = chromosome.name.as_slice();
            filler.process_string(&chromosome.sequence, &[b"0_".as_slice(), name].concat())?;
            filler.process_string(
                &reverse_complement(&chromosome.sequence),
                &[b"1_".as_slice(), name].concat(),
            )?;
        }

        let graph = &mut self.pack.graph;
        let iterator = graph.smart_edge_begin(false);
        let mut deleted = 0;
        while let Some(edge) = iterator.current() {
            if positions.get_edge_positions(edge).is_empty() {
                graph.delete_edge(edge);
                deleted += 1;
            }
            iterator.advance();
        }
        graph.remove_action_handler(iterator.handler_id());
        Self::compress_all(graph);
        eprintln!("Deleted with reference: {deleted} edges");
        Ok(())
    }

    fn remove_nearly_everything_by_coverage(
        &mut self,
        limit: f64,
        forbidden: &SmartVertexSet,
    ) -> io::Result<()> {
        self.coverage_filter(limit);
        self.plasmid_simplify(self.config.long_edge_length, forbidden, None)
    }

    fn get_nine_shape_components(&mut self) -> Vec<Vec<EdgeId>> {
        let graph = &self.pack.graph;
        self.components = Components::default();
        self.components.fill(graph, false);

        let mut result = Vec::new();
        for component in &self.components.list {
            if component.len() != 4 {
                continue;
            }
            let first = component[0];
            let length = self.components.edge_lengths[&first] / 2;
            if self.components.deadends_count[&first] != 2 {
                break;
            }
            let Some(incoming) = component.iter().copied().find(|&edge| {
                graph.is_dead_start(graph.edge_start(edge))
                    && (graph.edge_length(edge) as f64) < 0.3 * length as f64
            }) else {
                break;
            };
            let Some(circular) = component.iter().copied().find(|&edge| {
                graph.edge_start(edge) == graph.edge_end(edge)
                    && graph.edge_start(edge) == graph.edge_end(incoming)
            }) else {
                break;
            };
            result.push(vec![incoming, circular]);
        }
        result
    }

    fn output_suspicious_components(&mut self) -> io::Result<()> {
        let graph = &self.pack.graph;
        self.components = Components::default();
        self.components.fill(graph, true);
        let suffix = format!("{:_>4}", self.ext_limit);
        let filename = self.output_dir.join(format!("components{suffix}.fasta"));
        let mut output = BufWriter::new(File::create(filename)?);
        let mut component_count = 1;
        for component in &self.components.list {
            let first = component[0];
            let size = self.components.edge_lengths[&first] / 2;
            if size <= 1000 || size >= 200_000 || self.components.deadends_count[&first] > 4 {
                continue;
            }
            let mut coverages = Vec::new();
            let mut total_length = 0;
            // The upstream diagnostic edge set stays empty. Contig output tracks
            // its used edges with a separate graph-pack type.
            for &edge in component {
                let length = graph.edge_length(edge);
                coverages.push((graph.coverage(edge), length));
                total_length += length;
            }

            let average_coverage = CoverageUniformityAnalyzer::count_median_from_coverages(
                &mut coverages,
                total_length,
            );
            let near_median: usize = component
                .iter()
                .copied()
                .filter(|&edge| {
                    let coverage = graph.coverage(edge);
                    coverage > 0.7 * average_coverage && coverage < 1.3 * average_coverage
                })
                .map(|edge| graph.edge_length(edge))
                .sum();
            if xmath::ls(average_coverage, self.ext_limit as f64 * 1.3)
                || xmath::ls(near_median as f64, 0.8 * total_length as f64)
            {
                continue;
            }

            for (index, edge) in component
                .iter()
                .copied()
                .filter(|&edge| edge <= graph.conjugate_edge(edge))
                .enumerate()
            {
                writeln!(
                    output,
                    ">CUTOFF_{}_COMPONENT_{component_count}_EDGE_{}_length_{}_cov_{}_id_{edge}",
                    self.ext_limit,
                    index + 1,
                    graph.edge_length(edge),
                    format_general_float(graph.coverage(edge)),
                )?;
                writeln!(output, "{}", graph.edge_nucls(edge))?;
            }
            component_count += 1;
        }
        output.flush()
    }

    pub fn run_meta_pipeline(
        &mut self,
        library_count: usize,
        used_edges: &mut HashMap<EdgeId, usize>,
        forbidden_vertices: &mut Option<HashSet<VertexId>>,
        paths: &mut Option<PathContainer>,
    ) -> io::Result<()> {
        if self.config.reference_removal.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "reference-based chromosome removal is switched off upstream",
            ));
        }

        let first = forbidden_vertices.is_none();
        if first {
            output_edge_sequences(
                &self.pack.graph,
                &self.output_dir.join("before_chromosome_removal"),
            )?;
        }
        let vertices = forbidden_vertices
            .take()
            .unwrap_or_else(|| Self::fill_forbidden_set(&self.pack.graph));
        let forbidden = SmartContainer::new(&mut self.pack.graph, vertices);
        let used = UsedEdgeHandler::new(&mut self.pack.graph, std::mem::take(used_edges));
        let paired_indices = attach_paired_indices(
            &mut self.pack.graph,
            &mut self.pack.clustered_indices.as_mut_slice()[..library_count],
        );
        let scaffolding_indices = attach_paired_indices(
            &mut self.pack.graph,
            &mut self.pack.scaffolding_indices.as_mut_slice()[..library_count],
        );

        let result = self.run_meta_iteration(&forbidden, paths);

        restore_paired_indices(
            &mut self.pack.graph,
            &mut self.pack.clustered_indices.as_mut_slice()[..library_count],
            paired_indices,
        );
        restore_paired_indices(
            &mut self.pack.graph,
            &mut self.pack.scaffolding_indices.as_mut_slice()[..library_count],
            scaffolding_indices,
        );
        *forbidden_vertices = Some(std::mem::take(&mut *forbidden.lock()));
        self.pack
            .graph
            .remove_action_handler(forbidden.handler_id());
        *used_edges = used.detach(&mut self.pack.graph);
        result
    }

    fn run_meta_iteration(
        &mut self,
        forbidden: &SmartVertexSet,
        paths: &mut Option<PathContainer>,
    ) -> io::Result<()> {
        eprintln!(
            "Forbidden (initial tip ends) vertex size: {}",
            forbidden.lock().len()
        );
        self.output_suspicious_components()?;
        let suffix = format!("{:_>4}", self.ext_limit);
        output_edges_by_id(
            &self.pack.graph,
            &self.output_dir.join(format!("edges_before{suffix}")),
        )?;
        self.remove_nearly_everything_by_coverage(self.ext_limit as f64, forbidden)?;
        self.filter_small_components(forbidden)?;

        if self.config.output_linear {
            let components = self.get_nine_shape_components();
            let paths = paths.get_or_insert_with(PathContainer::new);
            paths.clear();
            for component in components {
                let graph = &self.pack.graph;
                paths.create_pair(graph, BidirectionalPath::from_edges(graph, component));
            }
        }
        Ok(())
    }

    pub fn run_isolated_pipeline(&mut self) -> io::Result<()> {
        let forbidden = SmartContainer::new(&mut self.pack.graph, HashSet::new());
        let result = self.remove_isolated_chromosome(&forbidden);
        self.pack
            .graph
            .remove_action_handler(forbidden.handler_id());
        result
    }

    fn remove_isolated_chromosome(&mut self, forbidden: &SmartVertexSet) -> io::Result<()> {
        let long_edge_bound = self.config.long_edge_length;
        let coverage_limits = self.config.relative_coverage;
        self.chromosome_coverage =
            self.remove_long_genomic_edges(long_edge_bound, coverage_limits, 0.0);
        self.plasmid_simplify(long_edge_bound, forbidden, None)?;
        for i in 0..Self::MAX_ITERATION_COUNT {
            let size = self.pack.graph.size();
            self.remove_long_genomic_edges(
                long_edge_bound,
                coverage_limits,
                self.chromosome_coverage,
            );
            eprintln!(
                "Before dead_end simplification {i} {} vertices in graph",
                self.pack.graph.size()
            );
            self.plasmid_simplify(long_edge_bound, forbidden, None)?;
            let new_size = self.pack.graph.size();
            if new_size == size {
                eprintln!("At iteration {i} graph was not changed");
                eprintln!("{new_size} vertices left");
                break;
            }
        }
        self.filter_small_components(forbidden)
    }

    fn filter_small_components(&mut self, forbidden: &SmartVertexSet) -> io::Result<()> {
        let old_vertex_weights = self.components.vertex_lengths.clone();
        let config = self.config;
        for i in 0..Self::MAX_ITERATION_COUNT {
            let graph = &mut self.pack.graph;
            let size = graph.size();
            self.components = Components::default();
            self.components.fill(graph, true);

            let iterator = graph.smart_edge_begin(false);
            while let Some(edge) = iterator.current() {
                let length = self.components.edge_lengths[&edge];
                let start = graph.edge_start(edge);
                if length < 2 * config.small_component_size
                    && graph.is_dead_start(start)
                    && graph.is_dead_end(graph.edge_end(edge))
                    && old_vertex_weights
                        .get(&start)
                        .is_some_and(|&old| old > length + config.long_edge_length * 2)
                {
                    graph.delete_edge(edge);
                }
                iterator.advance();
            }
            graph.remove_action_handler(iterator.handler_id());

            let iterator = graph.smart_edge_begin(false);
            while let Some(edge) = iterator.current() {
                let start = graph.edge_start(edge);
                let coverage = graph.coverage(edge);
                if self.components.edge_lengths[&edge] < 2 * config.small_component_size
                    && old_vertex_weights
                        .get(&start)
                        .is_some_and(|&old| old > config.small_component_size * 4)
                    && coverage
                        < self.chromosome_coverage
                            * (1.0 + config.small_component_relative_coverage)
                    && coverage
                        > self.chromosome_coverage
                            * (1.0 - config.small_component_relative_coverage)
                {
                    graph.delete_edge(edge);
                }
                iterator.advance();
            }
            graph.remove_action_handler(iterator.handler_id());

            let iterator = graph.smart_edge_begin(false);
            while let Some(edge) = iterator.current() {
                let should_leave = self.components.deadends_count[&edge] == 0
                    && graph.edge_length(edge) > config.min_isolated_length;
                if self.components.edge_lengths[&edge] < 2 * config.min_component_length
                    && !should_leave
                {
                    graph.delete_edge(edge);
                }
                iterator.advance();
            }
            graph.remove_action_handler(iterator.handler_id());

            Self::compress_all(graph);
            self.plasmid_simplify(config.long_edge_length, forbidden, None)?;

            let new_size = self.pack.graph.size();
            if new_size == size {
                eprintln!(
                    "At iteration {i} of small components additional filtering graph was not changed"
                );
                if new_size == 0 {
                    eprintln!("No putative extrachromosomal sequence remained!");
                } else {
                    eprintln!("After chromosome removal subroutine {new_size} vertices left");
                }
                break;
            }
        }
        Ok(())
    }
}

type AttachedPairedIndex = (HandlerId, Arc<RwLock<PairedInfoIndex>>);

fn attach_paired_indices(
    graph: &mut Graph,
    indices: &mut [PairedInfoIndex],
) -> Vec<AttachedPairedIndex> {
    indices
        .iter_mut()
        .map(|index| {
            let index = Arc::new(RwLock::new(std::mem::take(index)));
            let handler = PairedInfoIndexHandler::attach(graph, &index);
            (handler, index)
        })
        .collect()
}

fn restore_paired_indices(
    graph: &mut Graph,
    indices: &mut [PairedInfoIndex],
    attached: Vec<AttachedPairedIndex>,
) {
    for (index, (handler, storage)) in indices.iter_mut().zip(attached) {
        graph.remove_action_handler(handler);
        *index = std::mem::take(&mut *storage.write().expect("paired information"));
    }
}
