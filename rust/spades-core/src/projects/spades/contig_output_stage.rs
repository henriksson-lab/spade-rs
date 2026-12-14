// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::rc::Rc;

use crate::common::assembly_graph::{
    components::connected_component::ConnectedComponentCounter,
    core::graph::{EdgeId, Graph, VertexId},
    graph_support::contig_output::output_edge_sequences,
    paths::{
        bidirectional_path::BidirectionalPath,
        bidirectional_path_container::PathContainer,
        bidirectional_path_io::{
            bidirectional_path_output::{ContigWriter, FastgPathWriter, GfaPathWriter, Version},
            io_support::{
                ContigNameGenerator, DefaultContigNameGenerator, PlasmidContigNameGenerator,
                ScaffoldBreaker, TranscriptNameGenerator,
            },
        },
    },
};
use crate::common::configs::{
    config_common::InfoTree,
    launch_info::{LaunchInfo, PipelineType},
};
use crate::common::io::{
    append_suffix,
    dataset_support::read_converter::ReadConverter,
    reads::header_naming::{DEFAULT_CONTIG_PREFIX, add_component_id, make_contig_id_with_coverage},
    utils::edge_namer::{EdgeNamingF, basic_naming_f, id_naming_f},
};
use crate::common::math::xmath;
use crate::common::modules::path_extend::{pe_resolver::deduplicate, pe_utils::GraphCoverageMap};
use crate::common::pipeline::{
    graph_pack::GraphPack,
    stage::{AssemblyStage, SavesPolicy},
};
use crate::common::stages::construction::ConstructionContext;
use crate::common::utils::perf::serial_time_trace::scope;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Kind {
    BinaryContigs,
    EdgeSequences,
    GfaGraph,
    FastgGraph,
    FinalContigs,
    PlasmidContigs,
    Scaffolds,
}

pub type OutputList = BTreeMap<Kind, String>;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum OutputBrokenScaffolds {
    None,
    #[default]
    BreakGaps,
    BreakAll,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PlasmidOutputOptions {
    pub output_linear: bool,
    pub min_circular_length: usize,
    pub min_linear_length: usize,
}

#[derive(Clone, Debug)]
pub struct ContigOutputConfig {
    pub contigs_name: String,
    pub scaffolds_name: String,
    pub use_scaffolder: bool,
    pub scaffolder_enabled: bool,
    pub broken_scaffolds: OutputBrokenScaffolds,
    pub plasmid: Option<PlasmidOutputOptions>,
}

impl Default for ContigOutputConfig {
    fn default() -> Self {
        Self {
            contigs_name: "final_contigs".to_owned(),
            scaffolds_name: "scaffolds".to_owned(),
            use_scaffolder: true,
            scaffolder_enabled: true,
            broken_scaffolds: OutputBrokenScaffolds::default(),
            plasmid: None,
        }
    }
}

impl ContigOutputConfig {
    pub fn load(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut config = Self::default();
        config.apply_overlay(base)?;
        for overlay in overlays {
            config.apply_overlay(overlay)?;
        }
        Ok(config)
    }

    pub fn apply_overlay(&mut self, tree: &InfoTree) -> io::Result<()> {
        if let Some(name) = tree.get_optional("contig_output.contigs_name")? {
            self.contigs_name = name;
        }
        if let Some(name) = tree.get_optional("contig_output.scaffolds_name")? {
            self.scaffolds_name = name;
        }
        if let Some(enabled) = tree.get_optional("use_scaffolder")? {
            self.use_scaffolder = enabled;
        }
        if let Some(enabled) = tree.get_optional("pe.params.scaffolder.enabled")? {
            self.scaffolder_enabled = enabled;
        }
        if let Some(mode) = tree.get_optional::<String>("contig_output.output_broken_scaffolds")? {
            self.broken_scaffolds = match mode.as_str() {
                "none" => OutputBrokenScaffolds::None,
                "break_gaps" => OutputBrokenScaffolds::BreakGaps,
                "break_all" => OutputBrokenScaffolds::BreakAll,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid broken scaffolds mode {mode}"),
                    ));
                }
            };
        }
        if let Some(plasmid) = tree.child("plasmid") {
            let options = self
                .plasmid
                .get_or_insert_with(PlasmidOutputOptions::default);
            if let Some(output_linear) = plasmid.get_optional("output_linear")? {
                options.output_linear = output_linear;
            }
            if let Some(length) = plasmid.get_optional("min_circular_length")? {
                options.min_circular_length = length;
            }
            if let Some(length) = plasmid.get_optional("min_linear_length")? {
                options.min_linear_length = length;
            }
        }
        Ok(())
    }
}

/// The chromosome remover can populate these inputs before plasmid output.
#[derive(Default)]
pub struct PlasmidOutputState {
    pub used_edges: HashMap<EdgeId, usize>,
    pub paths: Option<PathContainer>,
    pub forbidden_vertices: Option<HashSet<VertexId>>,
}

pub struct ContigOutput {
    outputs: OutputList,
    config: ContigOutputConfig,
    flavour: String,
    package: String,
    plasmid_state: Rc<RefCell<PlasmidOutputState>>,
}

impl ContigOutput {
    pub fn new(
        outputs: OutputList,
        config: ContigOutputConfig,
        flavour: impl Into<String>,
        package: impl Into<String>,
    ) -> Self {
        Self {
            outputs,
            config,
            flavour: flavour.into(),
            package: package.into(),
            plasmid_state: Rc::default(),
        }
    }

    pub fn with_plasmid_state(mut self, state: Rc<RefCell<PlasmidOutputState>>) -> Self {
        self.plasmid_state = state;
        self
    }

    pub fn write_outputs(&mut self, launch: &LaunchInfo, pack: &GraphPack) -> io::Result<()> {
        let graph = &pack.graph;
        let output_dir = &launch.output_dir;
        let components = &pack.connected_component_counter;
        let add_component = matches!(
            launch.mode,
            PipelineType::Plasmid | PipelineType::Metaextrachromosomal
        ) && components.is_filled();

        if let Some(name) = self.outputs.get(&Kind::BinaryContigs) {
            let _scope = scope("ContigOutput::BinaryContigs", "");
            let directory = output_dir.join(name);
            create_dir_all(&directory)?;
            ReadConverter::convert_edge_sequences_to_binary_with_threads(
                graph,
                &directory,
                launch.max_threads,
            )?;
        }
        if let Some(name) = self.outputs.get(&Kind::EdgeSequences) {
            let _scope = scope("ContigOutput::EdgeSequences", "");
            output_edge_sequences(graph, &output_dir.join(name))?;
        }

        let mut gfa_stream = self
            .outputs
            .get(&Kind::GfaGraph)
            .map(|name| {
                File::create(append_suffix(&output_dir.join(name), ".gfa")).map(BufWriter::new)
            })
            .transpose()?;
        let mut gfa_writer = gfa_stream.as_mut().map(|stream| {
            let naming = graph_naming(id_naming_f(""), add_component, components);
            let version = if launch.gfa11 {
                Version::GfaV11
            } else {
                Version::GfaV12
            };
            GfaPathWriter::with_naming(graph, stream, naming, version)
        });
        if let Some(writer) = &mut gfa_writer {
            let _scope = scope("ContigOutput::GFAGraph", "");
            writer.write_segments_and_links(&self.flavour, &self.package)?;
        }

        let fastg_writer = self.outputs.get(&Kind::FastgGraph).map(|name| {
            let naming = graph_naming(basic_naming_f("EDGE"), add_component, components);
            FastgPathWriter::with_naming(
                graph,
                append_suffix(&output_dir.join(name), ".fastg"),
                naming,
            )
        });
        if let Some(writer) = &fastg_writer {
            let _scope = scope("ContigOutput::FASTGGraph", "");
            writer.write_segments_and_links()?;
        }

        let paths = &pack.exspander_paths;
        let final_contigs = self.outputs.get(&Kind::FinalContigs);
        let scaffolds = self.outputs.get(&Kind::Scaffolds);
        let plasmid_contigs = self.outputs.get(&Kind::PlasmidContigs);
        if !paths.is_empty()
            && (scaffolds.is_some() || final_contigs.is_some() || plasmid_contigs.is_some())
        {
            let _scope = scope("ContigOutput::ContigPaths", "");
            let naming = make_contig_name_generator(launch.mode, components);
            let mut writer = ContigWriter::with_name_generator(graph, naming);
            if let Some(min_overlap) = self
                .config
                .break_overlap(pack.k())
                .filter(|_| final_contigs.is_some() || plasmid_contigs.is_some())
            {
                let _scope = scope("ContigOutput::BrokenScaffolds", "");
                let broken = break_scaffold_paths(graph, paths, min_overlap);

                if let Some(name) = final_contigs {
                    let _scope = scope("ContigOutput::FinalContigs", "");
                    output_paths(
                        &mut writer,
                        &broken,
                        &output_dir.join(name),
                        fastg_writer.as_ref(),
                        None,
                    )?;
                }
                if let Some(name) = plasmid_contigs {
                    let _scope = scope("ContigOutput::PlasmidContigs", "");
                    let options = self.config.plasmid.ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "plasmid output requires plasmid length settings",
                        )
                    })?;
                    output_plasmid_paths(
                        graph,
                        &mut writer,
                        &broken,
                        &output_dir.join(name),
                        fastg_writer.as_ref(),
                        options,
                        &mut self.plasmid_state.borrow_mut(),
                    )?;
                }
            }
            if let Some(name) = scaffolds {
                let _scope = scope("ContigOutput::Scaffolds", "");
                output_paths(
                    &mut writer,
                    paths,
                    &output_dir.join(name),
                    fastg_writer.as_ref(),
                    gfa_writer.as_mut(),
                )?;
            }
            if launch.stage_diagnostics && launch.mode == PipelineType::Rna {
                writer.print_stats(|message| eprintln!("{message}"));
            }
        } else if let Some(name) = final_contigs {
            let _scope = scope("ContigOutput::FinalContigs", "");
            output_edge_sequences(graph, &output_dir.join(name))?;
        }

        drop(gfa_writer);
        if let Some(stream) = &mut gfa_stream {
            stream.flush()?;
        }
        Ok(())
    }
}

impl ContigOutputConfig {
    fn break_overlap(&self, k: u32) -> Option<i32> {
        if !(self.scaffolder_enabled && self.use_scaffolder) {
            return None;
        }
        match self.broken_scaffolds {
            OutputBrokenScaffolds::None => None,
            OutputBrokenScaffolds::BreakAll => Some(k as i32),
            OutputBrokenScaffolds::BreakGaps => Some(0),
        }
    }
}

fn break_scaffold_paths(graph: &Graph, paths: &PathContainer, min_overlap: i32) -> PathContainer {
    let mut broken = PathContainer::new();
    ScaffoldBreaker::new(min_overlap).break_paths(graph, paths, &mut broken);
    let coverage = GraphCoverageMap::from_paths(&broken, true);
    deduplicate(graph, &mut broken, &coverage, 0, 0, false);
    broken.filter_empty_paths();
    broken.sort_by_length(true);
    broken
}

/// Visit the sequence products of a short-read assembly in their FASTA order.
pub(crate) fn visit_sequence_products(
    launch: &LaunchInfo,
    pack: &GraphPack,
    config: &ContigOutputConfig,
    contigs: bool,
    scaffolds: bool,
    mut emit: impl FnMut(Kind, String, Vec<u8>, f64) -> io::Result<()>,
) -> io::Result<()> {
    let graph = &pack.graph;
    let paths = &pack.exspander_paths;
    if paths.is_empty() {
        if contigs {
            for (i, edge) in graph.canonical_edges().enumerate() {
                let sequence = graph.edge_nucls(edge).str().into_bytes();
                let coverage = graph.coverage(edge);
                let name = make_contig_id_with_coverage(
                    i + 1,
                    sequence.len(),
                    coverage,
                    DEFAULT_CONTIG_PREFIX,
                );
                emit(Kind::FinalContigs, name, sequence, coverage)?;
            }
        }
        return Ok(());
    }
    let naming = make_contig_name_generator(launch.mode, &pack.connected_component_counter);
    let mut writer = ContigWriter::with_name_generator(graph, naming);
    if let Some(overlap) = config.break_overlap(pack.k()).filter(|_| contigs) {
        let broken = break_scaffold_paths(graph, paths, overlap);
        for scaffold in writer.collect_paths(&broken) {
            let coverage = scaffold.coverage(graph);
            emit(
                Kind::FinalContigs,
                scaffold.name,
                scaffold.sequence,
                coverage,
            )?;
        }
    }
    if scaffolds {
        for scaffold in writer.collect_paths(paths) {
            let coverage = scaffold.coverage(graph);
            emit(Kind::Scaffolds, scaffold.name, scaffold.sequence, coverage)?;
        }
    }
    Ok(())
}

impl<C: ConstructionContext> AssemblyStage<C> for ContigOutput {
    fn name(&self) -> &str {
        "Contig Output"
    }
    fn id(&self) -> &str {
        "contig_output"
    }
    fn constant(&self) -> bool {
        true
    }
    fn save(&self, _: &C, _: &Path, _: Option<&str>) -> io::Result<()> {
        Ok(())
    }
    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        self.write_outputs(context.launch_info(), context.graph_pack())
    }
}

fn make_contig_name_generator(
    mode: PipelineType,
    components: &ConnectedComponentCounter,
) -> Box<dyn ContigNameGenerator + '_> {
    match mode {
        PipelineType::Plasmid => Box::new(PlasmidContigNameGenerator::new(components)),
        PipelineType::Rna => Box::new(TranscriptNameGenerator::default()),
        _ => Box::new(DefaultContigNameGenerator),
    }
}

fn plasmid_naming_f<'a>(
    naming: EdgeNamingF<'a>,
    components: &'a ConnectedComponentCounter,
) -> EdgeNamingF<'a> {
    Box::new(move |graph, edge| {
        add_component_id(&naming(graph, edge), components.get_component(graph, edge))
    })
}

fn graph_naming<'a>(
    naming: EdgeNamingF<'a>,
    add_component: bool,
    components: &'a ConnectedComponentCounter,
) -> EdgeNamingF<'a> {
    if add_component {
        plasmid_naming_f(naming, components)
    } else {
        naming
    }
}

fn output_paths(
    writer: &mut ContigWriter<'_, '_>,
    paths: &PathContainer,
    base: &Path,
    fastg: Option<&FastgPathWriter<'_, '_>>,
    mut gfa: Option<&mut GfaPathWriter<'_, '_, '_, BufWriter<File>>>,
) -> io::Result<()> {
    writer.output_paths_with_writer(paths, |storage| {
        ContigWriter::write_scaffolds(storage, append_suffix(base, ".fasta"))?;
        if let Some(fastg) = fastg {
            fastg.write_paths(storage, append_suffix(base, ".paths"))?;
        }
        if let Some(gfa) = &mut gfa {
            gfa.write_scaffold_paths(storage)?;
        }
        Ok(())
    })
}

fn check_used_path(
    graph: &Graph,
    path: &BidirectionalPath,
    used_edges: &mut HashMap<EdgeId, usize>,
) -> bool {
    const LARGE_FRACTION: f64 = 0.8;
    let edges: Vec<_> = path.iter().collect();
    let total_len: usize = edges.iter().map(|&edge| graph.edge_length(edge)).sum();
    let used_len: usize = edges
        .iter()
        .map(|edge| used_edges.get(edge).copied().unwrap_or(0))
        .sum();
    for edge in edges {
        for edge in [edge, graph.conjugate_edge(edge)] {
            used_edges.insert(edge, graph.edge_length(edge));
        }
    }
    xmath::ge(used_len as f64, total_len as f64 * LARGE_FRACTION)
}

fn get_circular_scaffolds(
    graph: &Graph,
    paths: &PathContainer,
    used_edges: &mut HashMap<EdgeId, usize>,
    min_length: usize,
) -> PathContainer {
    let mut result = PathContainer::new();
    for (path, _) in paths {
        if path.is_circular(graph)
            && !check_used_path(graph, path, used_edges)
            && path.length() >= min_length
        {
            result.create(graph, path.clone());
        }
    }
    result
}

fn get_tip_scaffolds(
    graph: &Graph,
    paths: &PathContainer,
    forbidden_vertices: &HashSet<VertexId>,
    used_edges: &mut HashMap<EdgeId, usize>,
    min_length: usize,
) -> PathContainer {
    let mut result = PathContainer::new();
    for (path, _) in paths {
        if path.length() >= min_length
            && !check_used_path(graph, path, used_edges)
            && forbidden_vertices.contains(&graph.edge_start(path.front()))
            && forbidden_vertices.contains(&graph.edge_end(path.back()))
        {
            result.create(graph, path.clone());
        }
    }
    result
}

fn output_plasmid_paths(
    graph: &Graph,
    writer: &mut ContigWriter<'_, '_>,
    paths: &PathContainer,
    base: &Path,
    fastg: Option<&FastgPathWriter<'_, '_>>,
    options: PlasmidOutputOptions,
    state: &mut PlasmidOutputState,
) -> io::Result<()> {
    let circulars = get_circular_scaffolds(
        graph,
        paths,
        &mut state.used_edges,
        options.min_circular_length,
    );
    output_paths(
        writer,
        &circulars,
        &append_suffix(base, ".circular"),
        fastg,
        None,
    )?;
    if options.output_linear {
        if let Some(repeats) = &state.paths {
            output_paths(
                writer,
                repeats,
                &append_suffix(base, ".linearrepeat"),
                fastg,
                None,
            )?;
        }
        let linears =
            state
                .forbidden_vertices
                .as_ref()
                .map_or_else(PathContainer::new, |forbidden| {
                    get_tip_scaffolds(
                        graph,
                        paths,
                        forbidden,
                        &mut state.used_edges,
                        options.min_linear_length,
                    )
                });
        output_paths(
            writer,
            &linears,
            &append_suffix(base, ".linears"),
            fastg,
            None,
        )?;
    }
    Ok(())
}
