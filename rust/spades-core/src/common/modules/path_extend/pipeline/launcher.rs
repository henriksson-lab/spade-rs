// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::collections::BTreeMap;
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

use crate::common::alignment::rna::ss_coverage::SsCoverageStorage;
use crate::common::assembly_graph::{
    core::{basic_graph_stats::nx, graph::Graph},
    graph_support::{
        basic_edge_conditions::EdgeCondition,
        coverage_uniformity_analyzer::CoverageUniformityAnalyzer,
    },
    paths::{
        bidirectional_path::{BidirectionalPath, PathGraph, ends_with_interstrand_bulge},
        bidirectional_path_container::PathContainer,
        bidirectional_path_io::bidirectional_path_output::ContigWriter,
    },
};
use crate::common::auxiliary_graphs::scaffold_graph::{
    scaffold_graph::ScaffoldGraph, scaffold_vertex::ScaffoldVertex,
};
use crate::common::configs::{
    launch_info::{Dataset, PipelineType},
    pe_config_struct::{PathFiltrationT, ScaffoldingMode},
};
use crate::common::library::library_fwd::LibraryType;
use crate::common::math::xmath;
use crate::common::modules::genome_consistance_checker::GenomeConsistenceChecker;
use crate::common::pipeline::graph_pack::GraphPack;
use crate::common::utils::perf::serial_time_trace::scope;

use super::super::{
    loop_traverser::LoopTraverser,
    paired_library::make_new_lib,
    path_extender::CompositeExtender,
    path_filter::{
        AbstractPathCondition, CoveragePathCondition, IsolatedPathCondition, LengthPathCondition,
    },
    path_visualizer::PathVisualizer,
    pe_resolver::{PathExtendResolver, deduplicate},
    pe_utils::GraphCoverageMap,
    scaff_supplementary::{
        ScaffoldingUniqueEdgeAnalyzer, ScaffoldingUniqueEdgeStorage, UniqueData, UsedUniqueStorage,
    },
    scaffolder2015::{
        connection_condition2015::{
            AssemblyGraphConnectionCondition, LengthLowerBound,
            ScaffoldGraphPairedConnectionCondition, SharedConnectionCondition,
        },
        path_polisher::{DijkstraGapCloser, MatePairGapCloser, PathGapCloser, PathPolisher},
        scaffold_graph_constructor::DefaultScaffoldGraphConstructor,
        scaffold_graph_visualizer::{
            ScaffoldEdgeColorer, ScaffoldGraphVisualizer, ScaffoldVertexSetColorer,
        },
    },
};
use super::extenders_logic::{Extenders, ExtendersGenerator};
use super::launch_support::{
    PathExtendLaunch, PathExtendParamsContainer, PeLaunchSupport, make_contig_name_generator,
};

#[derive(Default)]
pub struct PathExtendLauncher;

impl PathExtendLaunch for PathExtendLauncher {
    fn launch(
        &mut self,
        dataset: &Dataset,
        params: &PathExtendParamsContainer<'_>,
        pack: &mut GraphPack,
    ) -> io::Result<()> {
        LauncherRun::new(dataset, params, pack).launch()
    }
}

struct LauncherRun<'a, 'p, 'g> {
    dataset: &'a Dataset,
    params: &'p PathExtendParamsContainer<'a>,
    pack: &'g mut GraphPack,
    unique_data: UniqueData,
}

impl<'a, 'p, 'g> LauncherRun<'a, 'p, 'g> {
    fn new(
        dataset: &'a Dataset,
        params: &'p PathExtendParamsContainer<'a>,
        pack: &'g mut GraphPack,
    ) -> Self {
        let unique_data = UniqueData {
            min_unique_length: params.pset.scaffolding2015.unique_length_upper_bound,
            unique_variation: params.pset.uniqueness_analyser.unique_coverage_variation,
            ..UniqueData::default()
        };
        Self {
            dataset,
            params,
            pack,
            unique_data,
        }
    }

    fn check_coverage_uniformity(&self) {
        let _scope = scope("CheckCoverageUniformity", "");
        if self.params.mode != PipelineType::Base {
            return;
        }
        let graph = &self.pack.graph;
        let analyzer =
            CoverageUniformityAnalyzer::new(graph, 1000.min(nx(graph, 50.0).saturating_sub(1)));
        let median = analyzer.count_median_coverage();
        let fraction = analyzer.uniformity_fraction(self.unique_data.unique_variation, median);
        if xmath::ge(fraction, 0.8) && xmath::ge(median, 50.0) {
            eprintln!(
                "WARN Your data seems to have high uniform coverage depth. It is strongly recommended to use --isolate option."
            );
        }
    }

    fn estimate_unique_edges_params(&mut self) {
        let _scope = scope("EstimateUniqueEdgesParams", "");
        let options = &self.params.pset.uniqueness_analyser;
        if !options.enabled {
            return;
        }
        let support = PeLaunchSupport::new(self.dataset, self.params);
        self.unique_data.min_unique_length = self
            .unique_data
            .min_unique_length
            .max(support.find_max_mpis());
        let analyzer =
            CoverageUniformityAnalyzer::new(&self.pack.graph, self.unique_data.min_unique_length);
        let median = analyzer.count_median_coverage();
        let fraction = analyzer.uniformity_fraction(self.unique_data.unique_variation, median);
        if !xmath::gr(fraction, options.uniformity_fraction_threshold) {
            self.unique_data.unique_variation = options.nonuniform_coverage_variation;
        }
    }

    fn fill_unique_edge_storage(&mut self) {
        let _scope = scope("FillUniqueEdgeStorage", "");
        let analyzer = ScaffoldingUniqueEdgeAnalyzer::new(
            self.pack,
            self.unique_data.min_unique_length,
            self.unique_data.unique_variation,
        );
        analyzer.fill_unique_edge_storage(&mut self.unique_data.main_unique_storage);
    }

    fn add_scaff_unique_storage(&mut self, length: usize) {
        let analyzer = ScaffoldingUniqueEdgeAnalyzer::new(
            self.pack,
            length,
            self.unique_data.unique_variation,
        );
        let mut storage = ScaffoldingUniqueEdgeStorage::default();
        analyzer.fill_unique_edge_storage(&mut storage);
        self.unique_data.unique_storages.push(storage);
    }

    fn fill_mp_unique_edge_storages(&mut self) {
        let options = &self.params.pset.scaffolding2015;
        let step = options.unique_length_step;
        let lower_bound = options.unique_length_lower_bound.max(step);
        let mut length = self.unique_data.min_unique_length.saturating_sub(step);
        while step > 0 && length > lower_bound {
            self.add_scaff_unique_storage(length);
            length = length.saturating_sub(step);
        }
        if self.unique_data.min_unique_length > lower_bound {
            self.add_scaff_unique_storage(lower_bound);
        }
    }

    fn fill_path_container(&mut self, lib_index: usize, size_threshold: usize) -> io::Result<()> {
        let _scope = scope("PathExtend::FillPathContainer", "");
        let graph = &self.pack.graph;
        let kind = self.dataset.reads.libraries()[lib_index].library_type();
        let paths = &mut self.unique_data.long_reads_paths[lib_index];
        if kind == LibraryType::TrustedContigs {
            for path in self.pack.trusted_paths[lib_index].drain(..) {
                paths.create(graph, BidirectionalPath::from_simple(graph, path));
            }
        } else {
            let mut raw = Vec::new();
            self.pack.long_reads[lib_index].save_all_paths(&mut raw);
            for path in raw {
                if path.path().len() > size_threshold {
                    let seed = BidirectionalPath::from_edges(graph, path.path().to_vec());
                    let (first, conjugate) = paths.create_pair(graph, seed);
                    first.set_weight(path.weight() as f32);
                    conjugate.set_weight(path.weight() as f32);
                }
            }
        }
        let paths = &self.unique_data.long_reads_paths[lib_index];
        if kind == LibraryType::TrustedContigs {
            self.debug_output_paths(paths, "trusted_contigs")?;
        }
        self.unique_data.long_reads_cov_map[lib_index].add_paths(paths, false);
        Ok(())
    }

    fn fill_long_reads_coverage_maps(&mut self) -> io::Result<()> {
        let _scope = scope("PathExtend::FillLongReadsCoverageMaps", "");
        let support = PeLaunchSupport::new(self.dataset, self.params);
        for (i, library) in self.dataset.reads.libraries().iter().enumerate() {
            self.unique_data.long_reads_paths.push(PathContainer::new());
            self.unique_data
                .long_reads_cov_map
                .push(GraphCoverageMap::new());
            if support.is_for_single_read_extender(library) {
                self.fill_path_container(i, 1)?;
            }
        }
        Ok(())
    }

    fn fill_pb_unique_edge_storages(&mut self) {
        let _scope = scope("PathExtend::FillPBUniqueEdgeStorages", "");
        let analyzer = ScaffoldingUniqueEdgeAnalyzer::new(self.pack, 500, 0.5);
        if self.params.uneven_depth {
            let support = PeLaunchSupport::new(self.dataset, self.params);
            for (i, library) in self.dataset.reads.libraries().iter().enumerate() {
                if support.is_for_single_read_scaffolder(library) {
                    analyzer.fill_unique_edges_with_long_reads(
                        &self.unique_data.long_reads_cov_map[i],
                        &mut self.unique_data.unique_pb_storage,
                        support.get_long_reads_config(library.library_type()),
                    );
                }
            }
            for (i, library) in self.dataset.reads.libraries().iter().enumerate() {
                if library.library_type() == LibraryType::PairedEnd {
                    analyzer.clear_long_edges_with_paired_lib(
                        i,
                        &mut self.unique_data.unique_pb_storage,
                    );
                }
            }
        } else {
            analyzer.fill_unique_edge_storage(&mut self.unique_data.unique_pb_storage);
        }
    }

    fn write_paths(
        &self,
        paths: &PathContainer,
        filename: &Path,
        report_stats: bool,
    ) -> io::Result<()> {
        let names = make_contig_name_generator(self.params.mode, self.pack);
        let mut writer = ContigWriter::with_name_generator(&self.pack.graph, names);
        writer.output_paths_to_file(paths, filename)?;
        if report_stats {
            writer.print_stats(|message| eprintln!("{message}"));
        }
        Ok(())
    }

    fn debug_output_paths(&self, paths: &PathContainer, name: &str) -> io::Result<()> {
        if !self.params.pe_cfg.debug_output {
            return Ok(());
        }
        self.write_paths(
            paths,
            &self.params.etc_dir.join(format!("{name}.fasta")),
            false,
        )?;
        if self.params.pe_cfg.output.write_paths {
            let mut stream = BufWriter::new(File::create(
                self.params.etc_dir.join(format!("{name}.dat")),
            )?);
            for (path, _) in paths {
                stream.write_all(path.str(&self.pack.graph).as_bytes())?;
            }
            stream.flush()?;
        }
        if self.params.pe_cfg.viz.print_paths {
            PathVisualizer::new().write_graph_with_paths_simple(
                self.pack,
                &self.params.etc_dir.join(format!("{name}.dot")),
                name,
                paths,
            )?;
        }
        Ok(())
    }

    fn remove_overlaps_and_artifacts(
        &self,
        paths: &mut PathContainer,
        coverage: &Arc<GraphCoverageMap>,
        resolver: &PathExtendResolver<'_>,
    ) {
        let _scope = scope("PathExtend::RemoveOverlapsAndArtifacts", "");
        let graph = &self.pack.graph;
        let min_edge_len = self.params.min_edge_len;
        let max_path_diff = self.params.max_path_diff;
        deduplicate(graph, paths, coverage, min_edge_len, max_path_diff, false);
        let options = &self.params.pset.overlap_removal;
        if options.enabled {
            resolver.remove_overlaps(
                paths,
                coverage,
                min_edge_len,
                max_path_diff,
                options.end_start_only,
                options.cut_all,
            );
        }
        if self.params.avoid_rc_connections {
            filter_interstrand_bulges(graph, paths);
        }
        resolver.add_uncovered_edges(paths, coverage);
        paths.sort_by_length(true);
    }

    fn clean_paths(&self, paths: &mut PathContainer, options: &PathFiltrationT) {
        let _scope = scope("PathExtend::CleanPaths", "");
        if options.enabled {
            let graph = &self.pack.graph;
            let length = LengthPathCondition::new(
                self.get_length_cutoff(options.min_length, options.rel_cutoff),
            );
            paths.filter_paths(|path| length.check(path));

            let coverage = CoveragePathCondition::new(graph, options.min_coverage);
            let length = LengthPathCondition::new(self.get_length_cutoff(
                options.min_length_for_low_covered,
                options.rel_low_covered_cutoff,
            ));
            paths.filter_paths(|path| coverage.check(path) && length.check(path));

            let isolated = IsolatedPathCondition::new(graph);
            let length = LengthPathCondition::new(
                self.get_length_cutoff(options.isolated_min_length, options.rel_isolated_cutoff),
            );
            let coverage = CoveragePathCondition::new(graph, options.isolated_min_cov);
            paths.filter_paths(|path| {
                isolated.check(path) && length.check(path) && coverage.check(path)
            });
        }
        paths.sort_by_length(true);
    }

    fn get_length_cutoff(&self, absolute: usize, relative: f64) -> usize {
        let k = self.pack.k() as i32;
        let relative = (relative * self.dataset.read_length as f64) as i32 - k;
        let absolute = absolute as i32 - k;
        relative.max(absolute).max(0) as usize
    }

    fn traverse_loops(&self, paths: &mut PathContainer, coverage: &GraphCoverageMap) {
        let _scope = scope("PathExtend::TraverseLoops", "");
        let options = &self.params.pset.loop_traversal;
        LoopTraverser::new(
            &self.pack.graph,
            coverage,
            options.min_edge_length,
            options.max_component_size,
            options.max_path_length,
        )
        .traverse_all_loops();
        paths.sort_by_length(true);
    }

    fn polish_paths(&self, paths: &PathContainer) -> PathContainer {
        let _scope = scope("PathExtend::PolishPaths", "");
        let graph = &self.pack.graph;
        let limit = self.params.max_polisher_gap;
        let mut closers: Vec<Box<dyn PathGapCloser>> =
            vec![Box::new(DijkstraGapCloser::new(graph, limit))];
        for (i, library) in self.dataset.reads.libraries().iter().enumerate() {
            if library.is_mate_pair() {
                let paired = make_new_lib(graph, library, &self.pack.unclustered_indices[i]);
                closers.push(Box::new(MatePairGapCloser::new(
                    graph,
                    limit,
                    paired,
                    &self.unique_data.main_unique_storage,
                )));
            }
        }
        let polisher = PathPolisher::new(graph, closers);
        let mut result = polisher.polish_paths(paths);
        if self.params.stage_diagnostics {
            polisher.info_about_gaps(&result, |message| eprintln!("{message}"));
        }
        result.sort_by_length(true);
        result
    }

    fn filter_paths(&self, contig_paths: &mut PathContainer) -> io::Result<()> {
        let _scope = scope("PathExtend::FilterPaths", "");
        let mut default = None;
        for (name, options) in &self.params.pset.path_filtration {
            if !options.enabled {
                continue;
            }
            if name == "default" {
                default = Some(options);
            } else {
                let mut paths = PathContainer::from_pairs(&*contig_paths);
                self.clean_paths(&mut paths, options);
                self.debug_output_paths(&paths, &format!("{name}_final_paths"))?;
                self.write_paths(
                    &paths,
                    &self
                        .params
                        .output_dir
                        .join(format!("{name}_filtered_final_paths.fasta")),
                    self.params.stage_diagnostics,
                )?;
            }
        }
        if let Some(options) = default {
            self.clean_paths(contig_paths, options);
            self.debug_output_paths(contig_paths, "final_paths")?;
        }
        Ok(())
    }

    fn add_fl_paths(&self, paths: &mut PathContainer) {
        let _scope = scope("PathExtend::AddFLPaths", "");
        let graph = &self.pack.graph;
        let mut added = false;
        for (i, library) in self.dataset.reads.libraries().iter().enumerate() {
            if library.is_full_length_rna_lib() {
                let mut raw = Vec::new();
                self.pack.long_reads[i].save_all_paths(&mut raw);
                for path in raw {
                    let seed = BidirectionalPath::from_edges(graph, path.path().to_vec());
                    let (forward, conjugate) = paths.create_pair(graph, seed);
                    forward.set_weight(path.weight() as f32);
                    conjugate.set_weight(path.weight() as f32);
                }
                added = true;
            }
        }
        if added {
            let coverage = GraphCoverageMap::from_paths(paths, false);
            deduplicate(
                graph,
                paths,
                &coverage,
                self.params.min_edge_len,
                self.params.max_path_diff,
                false,
            );
            paths.sort_by_length(true);
        }
    }

    fn select_strand_specific_paths(&self, paths: &mut PathContainer) {
        if !self.params.ss.ss_enabled {
            return;
        }
        let _scope = scope("PathExtend::SelectStrandSpecificPaths", "");
        let Some(lib_index) = self
            .dataset
            .reads
            .libraries()
            .iter()
            .position(|lib| lib.is_graph_constructable())
        else {
            return;
        };
        let switcher = PathContainerCoverageSwitcher::new(
            &self.pack.graph,
            &self.pack.ss_coverage[lib_index],
            self.params.ss.antisense,
        );
        switcher.apply(paths);
    }

    fn is_plasmid_pipeline(&self) -> bool {
        matches!(
            self.params.mode,
            PipelineType::Plasmid | PipelineType::Metaextrachromosomal
        )
    }

    fn prepare_extender_storage(&mut self) -> io::Result<()> {
        let support = PeLaunchSupport::new(self.dataset, self.params);
        if !self.is_plasmid_pipeline()
            && (support.single_reads_mapped() || support.has_long_reads())
        {
            self.fill_long_reads_coverage_maps()?;
        }
        if self.params.pset.sm != ScaffoldingMode::Old {
            if !self.is_plasmid_pipeline() && support.has_long_reads() {
                self.fill_pb_unique_edge_storages();
            }
            if support.has_mp_reads() {
                self.fill_mp_unique_edge_storages();
            }
        }
        Ok(())
    }

    fn construct_extenders<'r>(
        &'r self,
        coverage: &'r Arc<GraphCoverageMap>,
        used: &'r UsedUniqueStorage<'r>,
        support: &'r PeLaunchSupport<'r, 'r>,
    ) -> io::Result<Extenders<'r>> {
        let _scope = scope("PathExtend::ConstructExtenders", "");
        let generator = ExtendersGenerator::new(
            self.dataset,
            self.params,
            self.pack,
            coverage,
            &self.unique_data,
            used,
            support,
        );
        let mut extenders = generator.make_basic_extenders()?;
        if self.params.pset.sm != ScaffoldingMode::Old {
            if !self.is_plasmid_pipeline() && support.has_long_reads() {
                extenders.extend(generator.make_pb_scaffolding_extenders());
            }
            if support.has_mp_reads() {
                extenders.extend(generator.make_mp_extenders()?);
            }
        }
        if self.params.pset.use_coordinated_coverage {
            extenders.extend(generator.make_coverage_extenders());
        }
        Ok(extenders)
    }

    fn construct_paired_connection_conditions<'r>(
        &'r self,
        edge_storage: &'r ScaffoldingUniqueEdgeStorage,
    ) -> Vec<SharedConnectionCondition<'r>> {
        let _scope = scope("ConstructPairedConnectionConditions", "");
        let graph = &self.pack.graph;
        let params = &self.params.pset.scaffold_graph_params;
        let mut conditions = Vec::<SharedConnectionCondition<'r>>::new();
        for (index, library) in self.dataset.reads.libraries().iter().enumerate() {
            if !library.is_paired() {
                continue;
            }

            let paired = if library.is_mate_pair() {
                make_new_lib(graph, library, &self.pack.unclustered_indices[index])
            } else if library.library_type() == LibraryType::PairedEnd {
                make_new_lib(graph, library, &self.pack.clustered_indices[index])
            } else {
                continue;
            };
            conditions.push(Arc::new(ScaffoldGraphPairedConnectionCondition::new(
                graph,
                edge_storage.unique_edges(),
                paired,
                index,
                params.always_add,
                params.never_add,
                params.relative_threshold,
            )));
        }
        conditions
    }

    fn construct_scaffold_graph(
        &self,
        edge_storage: &ScaffoldingUniqueEdgeStorage,
    ) -> ScaffoldGraph<'_> {
        let graph = &self.pack.graph;
        let params = &self.params.pset.scaffold_graph_params;
        let min_length = LengthLowerBound::new(graph, edge_storage.min_length());
        let edge_condition = |edge| min_length.check(graph, edge);
        let mut conditions = self.construct_paired_connection_conditions(edge_storage);
        if params.use_graph_connectivity {
            let mut assembly_condition =
                AssemblyGraphConnectionCondition::new(graph, params.max_path_length, edge_storage);
            assembly_condition.add_interesting_edges(edge_condition);
            conditions.push(Arc::new(assembly_condition));
        }

        DefaultScaffoldGraphConstructor::new(
            graph,
            edge_storage.unique_edges(),
            &conditions,
            edge_condition,
        )
        .construct()
    }

    fn print_scaffold_graph(
        &self,
        graph: &ScaffoldGraph<'_>,
        labels: &BTreeMap<ScaffoldVertex, String>,
    ) -> io::Result<()> {
        let highlighted_vertices = self
            .unique_data
            .main_unique_storage
            .iter()
            .map(ScaffoldVertex::from)
            .collect();
        let visualizer = ScaffoldGraphVisualizer::new(graph, labels);
        let mut dot = BufWriter::new(File::create(
            self.params.etc_dir.join("scaffold_graph_single.dot"),
        )?);
        visualizer.visualize(
            &mut dot,
            &ScaffoldVertexSetColorer::new(&highlighted_vertices),
            &ScaffoldEdgeColorer,
        )?;
        dot.flush()?;
        let mut data = BufWriter::new(File::create(
            self.params.etc_dir.join("scaffold_graph.data"),
        )?);
        graph.print(&mut data)?;
        data.flush()
    }

    fn make_and_output_scaffold_graph(&mut self) -> io::Result<()> {
        let _scope = scope("MakeAndOutputScaffoldGraph", "");
        let storage = &self.unique_data.main_unique_storage;
        if !self.params.pset.scaffold_graph_params.output {
            self.construct_scaffold_graph(storage);
            return Ok(());
        }

        let params = &self.params.pset.genome_consistency_checker;
        let labels = {
            let checker = GenomeConsistenceChecker::new(
                self.pack,
                params.max_gap,
                params.relative_max_gap,
                storage.min_length(),
                storage,
                &self.unique_data.long_reads_cov_map,
                &self.dataset.reads,
            )?;
            checker
                .edge_labels()
                .into_iter()
                .map(|(edge, label)| (ScaffoldVertex::from(edge), label))
                .collect()
        };
        let graph = self.construct_scaffold_graph(storage);
        self.print_scaffold_graph(&graph, &labels)
    }

    fn count_misassemblies_with_reference(&mut self, paths: &PathContainer) -> io::Result<()> {
        if self.pack.genome.size() == 0 {
            return Ok(());
        }

        let params = &self.params.pset.genome_consistency_checker;
        let mut temporary_storage = ScaffoldingUniqueEdgeStorage::default();
        let (storage, unresolvable_gap) = if params.use_main_storage {
            let storage = &self.unique_data.main_unique_storage;
            (storage, storage.min_length())
        } else {
            let analyzer = ScaffoldingUniqueEdgeAnalyzer::new(
                self.pack,
                params.unique_length,
                self.unique_data.unique_variation,
            );
            analyzer.fill_unique_edge_storage(&mut temporary_storage);
            (&temporary_storage, params.unresolvable_jump)
        };
        let checker = GenomeConsistenceChecker::new(
            self.pack,
            params.max_gap,
            params.relative_max_gap,
            unresolvable_gap,
            storage,
            &self.unique_data.long_reads_cov_map,
            &self.dataset.reads,
        )?;
        let mut total_misassemblies = 0;
        let mut gap_misassemblies = 0;
        for (path, conjugate) in paths {
            let score = checker.count_misassemblies(path);
            if score.misassemblies > 0 {
                eprintln!(
                    "There are {} misassemblies in path {}",
                    score.misassemblies,
                    path.get_id()
                );
                total_misassemblies += score.misassemblies;
            }
            if score.wrong_gap_size > 0 {
                eprintln!(
                    "There are {} wrong gaps in path {}",
                    score.wrong_gap_size,
                    path.get_id()
                );
                gap_misassemblies += score.wrong_gap_size;
            }
            checker.check_path_end(path);
            checker.check_path_end(conjugate);
        }
        eprintln!(
            "In total found {total_misassemblies} misassemblies and {gap_misassemblies} gaps."
        );
        Ok(())
    }

    fn launch(mut self) -> io::Result<()> {
        let _scope = scope("PathExtend", "");
        create_dir_all(&self.params.output_dir)?;
        create_dir_all(&self.params.etc_dir)?;
        self.check_coverage_uniformity();
        let support = PeLaunchSupport::new(self.dataset, self.params);
        if !self.is_plasmid_pipeline() && support.needs_unique_edge_storage() {
            let _scope = scope("FillUniqueEdges", "");
            self.estimate_unique_edges_params();
            self.fill_unique_edge_storage();
        }

        if self.params.pset.scaffold_graph_params.construct {
            self.make_and_output_scaffold_graph()?;
        }

        let mut fl_paths = PathContainer::new();
        self.add_fl_paths(&mut fl_paths);
        if !fl_paths.is_empty() {
            self.write_paths(
                &fl_paths,
                &self.params.output_dir.join("fl_transcripts.fasta"),
                false,
            )?;
        }
        let mut seeds = PathExtendResolver::new(&self.pack.graph).make_simple_seeds();
        seeds.sort_by_length(true);
        self.debug_output_paths(&seeds, "init_paths")?;
        if self.params.pe_cfg.debug_output {
            make_conjugate_edge_pairs_dump(&self.pack.graph, &self.params.output_dir)?;
        }
        self.prepare_extender_storage()?;

        let graph = &self.pack.graph;
        let resolver = PathExtendResolver::new(graph);
        let mut contig_paths = {
            let coverage = GraphCoverageMap::new();
            let used = UsedUniqueStorage::new(&self.unique_data.main_unique_storage, graph);
            let extenders = self.construct_extenders(&coverage, &used, &support)?;
            let mut composite = CompositeExtender::new(graph, &coverage, &used, extenders);
            let mut paths = resolver.extend_seeds(&seeds, &mut composite);
            seeds.clear();
            self.debug_output_paths(&paths, "raw_paths")?;
            self.remove_overlaps_and_artifacts(&mut paths, &coverage, &resolver);
            self.debug_output_paths(&paths, "before_path_polishing")?;
            self.polish_paths(&paths)
        };

        let polished = GraphCoverageMap::from_paths(&contig_paths, true);
        self.debug_output_paths(&contig_paths, "polished_paths")?;
        self.traverse_loops(&mut contig_paths, &polished);
        self.debug_output_paths(&contig_paths, "loop_traveresed")?;
        self.remove_overlaps_and_artifacts(&mut contig_paths, &polished, &resolver);
        self.debug_output_paths(&contig_paths, "overlap_removed")?;
        self.add_fl_paths(&mut contig_paths);
        self.select_strand_specific_paths(&mut contig_paths);
        self.filter_paths(&mut contig_paths)?;
        self.count_misassemblies_with_reference(&contig_paths)?;
        self.pack.exspander_paths = contig_paths;
        Ok(())
    }
}

pub fn filter_interstrand_bulges(graph: &PathGraph, paths: &PathContainer) {
    let _scope = scope("FilterInterstandBulges", "");
    for (path, conjugate) in paths {
        if ends_with_interstrand_bulge(graph, path) {
            path.pop_back(graph);
        }
        if ends_with_interstrand_bulge(graph, conjugate) {
            conjugate.pop_back(graph);
        }
    }
}

struct PathContainerCoverageSwitcher<'a> {
    graph: &'a PathGraph,
    coverage: &'a SsCoverageStorage,
    antisense: bool,
}

impl<'a> PathContainerCoverageSwitcher<'a> {
    fn new(graph: &'a PathGraph, coverage: &'a SsCoverageStorage, antisense: bool) -> Self {
        Self {
            graph,
            coverage,
            antisense,
        }
    }

    fn calculate_coverage(&self, path: &BidirectionalPath, reverse: bool) -> f64 {
        let mut coverage = 0.0;
        let mut length = 0.0;
        for edge in path.iter() {
            let edge_len = self.graph.edge_length(edge) as f64;
            coverage += self.coverage.get_coverage(self.graph, edge, reverse) * edge_len;
            length += edge_len;
        }
        coverage / length
    }

    fn apply(&self, paths: &mut PathContainer) {
        for i in 0..paths.size() {
            let path_coverage = self.calculate_coverage(paths.get(i), self.antisense);
            let conjugate_coverage =
                self.calculate_coverage(paths.get_conjugate(i), self.antisense);
            if xmath::ls(path_coverage, conjugate_coverage) {
                paths.swap(i);
            }
        }
    }
}

fn make_conjugate_edge_pairs_dump(graph: &Graph, output: &Path) -> io::Result<()> {
    let mut stream = BufWriter::new(File::create(output.join("conjugate_edge_pairs_dump.info"))?);
    for edge in graph.canonical_edges() {
        writeln!(stream, "{edge} {}", graph.conjugate_edge(edge))?;
    }
    stream.flush()
}
