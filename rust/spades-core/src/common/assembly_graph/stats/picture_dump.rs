// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeSet,
    fs,
    io::{self, Write},
    path::{Component, Path, PathBuf},
};

use crate::common::{
    alignment::{
        edge_index::EdgeIndex, kmer_mapper::KmerMapper, sequence_mapper::BasicSequenceMapper,
        sequence_mapper_fwd::SequenceMapper,
    },
    configs::{
        config_common::{InfoTree, load},
        launch_info::LaunchInfo,
    },
    io::{
        binary::{
            basic::BasicGraphIo,
            graph_pack::{BasePackIo, FullPackIo},
            io_base::IoBase,
            paired_index::PairedIndicesIo,
        },
        reads::{file_read_flags::FileReadFlags, io_helper::easy_stream, single_read::SingleRead},
    },
    pipeline::{
        graph_pack::GraphPack,
        graph_pack_helpers::{ensure_basic_mapping, ensure_debug_info},
        sequence_mapper_gp_api::mapper_instance,
    },
    sequence::{nucl::is_nucl, rtseq::RtSeq, sequence::Sequence},
    visualization::{
        graph_colorer::{CompositeGraphColorer, GraphColorer, default_colorer_with_paths},
        graph_labeler::{DefaultLabeler, GraphLabeler},
        position_filler::fill_pos_from_file,
        visualization_utils::{
            write_components, write_components_along_path, write_labeled_component,
            write_simple_component,
        },
    },
};

use super::{
    super::{
        components::{
            graph_component::GraphComponent,
            splitters::{
                ReliableNeighbourhoodFinder, reliable_splitter, standard_splitter,
                vertex_neighborhood,
            },
        },
        core::graph::{EdgeId, Graph},
        paths::mapping_path::MappingPath,
    },
    statistics::{
        AbstractStatCounter, BlackEdgesStat, IsolatedEdgesStat, NStat, SelfComplementStat,
        StatList, VertexEdgeStat,
    },
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum InfoPrinterPos {
    Default,
    BeforeRawSimplification,
    BeforeFirstGapCloser,
    BeforeSimplification,
    BeforePostSimplification,
    FinalSimplified,
    FinalGapClosed,
    BeforeRepeatResolution,
}

impl InfoPrinterPos {
    const POSITIONS: [Self; 8] = [
        Self::Default,
        Self::BeforeRawSimplification,
        Self::BeforeFirstGapCloser,
        Self::BeforeSimplification,
        Self::BeforePostSimplification,
        Self::FinalSimplified,
        Self::FinalGapClosed,
        Self::BeforeRepeatResolution,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::Default => "default",
            Self::BeforeRawSimplification => "before_raw_simplification",
            Self::BeforeFirstGapCloser => "before_first_gap_closer",
            Self::BeforeSimplification => "before_simplification",
            Self::BeforePostSimplification => "before_post_simplification",
            Self::FinalSimplified => "final_simplified",
            Self::FinalGapClosed => "final_gap_closed",
            Self::BeforeRepeatResolution => "before_repeat_resolution",
        }
    }
}

#[derive(Clone, Default)]
struct InfoPrinterSettings {
    basic_stats: bool,
    lib_info: bool,
    extended_stats: bool,
    write_components: bool,
    components_for_kmer: String,
    components_for_genome_pos: String,
    write_components_along_genome: bool,
    write_components_along_contigs: bool,
    save_full_graph: bool,
    save_all: bool,
    save_graph_pack: bool,
    write_full_graph: bool,
    write_full_nc_graph: bool,
    write_error_loc: bool,
}

impl InfoPrinterSettings {
    fn load(&mut self, node: &InfoTree, complete: bool) -> io::Result<()> {
        macro_rules! field {
            ($($name:ident),+ $(,)?) => {
                $(load(&mut self.$name, node, stringify!($name), complete)?;)+
            }
        }
        field!(
            basic_stats,
            lib_info,
            extended_stats,
            write_components,
            components_for_kmer,
            components_for_genome_pos,
            write_components_along_genome,
            write_components_along_contigs,
            save_full_graph,
            save_all,
            save_graph_pack,
            write_full_graph,
            write_full_nc_graph,
            write_error_loc,
        );
        Ok(())
    }

    fn draws(&self) -> bool {
        self.write_error_loc
            || self.write_full_graph
            || self.write_full_nc_graph
            || self.write_components
            || !self.components_for_kmer.is_empty()
            || self.write_components_along_genome
            || self.write_components_along_contigs
            || !self.components_for_genome_pos.is_empty()
    }
}

#[derive(Default)]
pub struct DetailInfoPrinter {
    settings: [InfoPrinterSettings; InfoPrinterPos::POSITIONS.len()],
    contigs_for_threading: PathBuf,
    contigs_to_analyze: PathBuf,
    call_count: usize,
}

impl DetailInfoPrinter {
    pub fn from_info(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut printer = Self::default();
        for node in std::iter::once(base).chain(overlays) {
            if let Some(section) = node.child("info_printers") {
                printer.load_settings(section)?;
            }
            if node.get_optional("save_gp")?.unwrap_or(false) {
                printer.settings[InfoPrinterPos::BeforeRepeatResolution as usize].save_graph_pack =
                    true;
            }
            if let Some(path) = node.get_optional("pos.contigs_for_threading")? {
                printer.contigs_for_threading = path;
            }
            if let Some(path) = node.get_optional("pos.contigs_to_analyze")? {
                printer.contigs_to_analyze = path;
            }
        }
        Ok(printer)
    }

    fn load_settings(&mut self, section: &InfoTree) -> io::Result<()> {
        let mut default = InfoPrinterSettings::default();
        default.load(
            section.child("default").ok_or_else(|| {
                invalid_input("missing configuration section: info_printers.default")
            })?,
            true,
        )?;
        for position in InfoPrinterPos::POSITIONS {
            let mut settings = default.clone();
            if position != InfoPrinterPos::Default
                && let Some(section) = section.child(position.name())
            {
                settings.load(section, false)?;
            }
            self.settings[position as usize] = settings;
        }
        Ok(())
    }

    pub fn print(
        &mut self,
        pack: &mut GraphPack,
        launch: &LaunchInfo,
        position: InfoPrinterPos,
        folder_suffix: &str,
    ) -> io::Result<()> {
        let position_name = format!("{}{folder_suffix}", position.name());
        self.produce_detailed_info(
            pack,
            launch,
            position,
            &position_name,
            &mut io::stderr().lock(),
        )
    }

    pub fn prepare_for_drawing(&self, pack: &mut GraphPack) -> io::Result<()> {
        prepare_for_drawing(pack, &self.contigs_for_threading, &self.contigs_to_analyze)
    }

    fn produce_detailed_info(
        &mut self,
        pack: &mut GraphPack,
        launch: &LaunchInfo,
        position: InfoPrinterPos,
        position_name: &str,
        log: &mut dyn Write,
    ) -> io::Result<()> {
        let settings = &self.settings[position as usize];
        let folder = &launch.output_dir;
        if settings.basic_stats {
            let stats = VertexEdgeStat::new(&pack.graph);
            writeln!(
                log,
                "Number of vertices : {}, number of edges : {}, sum length of edges : {}",
                stats.vertices(),
                stats.edges(),
                stats.edge_length()
            )?;
        }

        if settings.save_graph_pack {
            let saves = numbered_directory(folder, "saves", position_name, &mut self.call_count)?;
            let prefix = saves.join("graph_pack");
            BasePackIo::default().save(&prefix, pack)?;
            PairedIndicesIo::for_graph(&pack.graph).save(&prefix, &pack.clustered_indices)?;
        }
        if settings.save_all {
            let saves = numbered_directory(folder, "saves", position_name, &mut self.call_count)?;
            let lib_data_prefix = saves.join("saves");
            writeln!(log, "Saving current state to {}", lib_data_prefix.display())?;
            FullPackIo::default().save(&saves.join("graph_pack"), pack)?;
            launch.dataset.write_lib_data(&lib_data_prefix)?;
        }
        if settings.save_full_graph {
            let saves = numbered_directory(folder, "saves", position_name, &mut self.call_count)?;
            BasicGraphIo::default().save(&saves.join("graph"), &pack.graph)?;
        }
        if settings.lib_info {
            let saves = numbered_directory(folder, "saves", position_name, &mut self.call_count)?;
            launch.dataset.write_lib_data(&saves.join("lib_info"))?;
        }
        if (settings.extended_stats || settings.draws()) && !launch.developer_mode {
            return Err(invalid_input(format!(
                "Graph diagnostics at {} require developer mode",
                position.name()
            )));
        }
        if settings.extended_stats {
            ensure_basic_mapping(pack, true)?;
            count_stats(pack, folder, log)?;
        }
        if !settings.draws() {
            return Ok(());
        }

        let pictures = numbered_directory(folder, "pictures", position_name, &mut self.call_count)?;
        self.prepare_for_drawing(pack)?;
        let graph = &pack.graph;
        let labeler = DefaultLabeler::new(graph, Some(&pack.edge_positions));
        let colorer = default_colorer(pack);
        let path = find_genome_mapping_path(&pack.genome.get_sequence(), pack);

        if settings.write_error_loc {
            let output = pictures.join("error_loc");
            fs::create_dir_all(&output)?;
            write_error_loc(graph, &output, &colorer, &labeler, log)?;
        }
        if settings.write_full_graph {
            write_labeled_component(
                &GraphComponent::whole_graph(graph, ""),
                &pictures.join("full_graph.dot"),
                &colorer,
                &labeler,
            )?;
        }
        if settings.write_full_nc_graph {
            write_simple_component(
                &GraphComponent::whole_graph(graph, ""),
                &pictures.join("nc_full_graph.dot"),
                &colorer,
                &labeler,
            )?;
        }
        if settings.write_components {
            let output = pictures.join("components");
            fs::create_dir_all(&output)?;
            let splitter = reliable_splitter(graph, DEFAULT_EDGE_LENGTH_BOUND, DEFAULT_MAX_SIZE);
            write_components(graph, &output, splitter, &colorer, &labeler)?;
        }
        if !settings.components_for_kmer.is_empty() {
            let output = pictures.join("kmer_loc");
            fs::create_dir_all(&output)?;
            let length = pack.k() as usize + 1;
            let kmer = settings.components_for_kmer.as_bytes();
            let kmer = kmer
                .get(..length)
                .filter(|text| text.iter().all(|&base| is_nucl(base.to_ascii_uppercase())))
                .ok_or_else(|| {
                    invalid_input(format!(
                        "components_for_kmer requires at least {length} DNA bases"
                    ))
                })?;
            let kmer = RtSeq::from_sequence(length, kmer, 0);
            write_kmer_component(
                pack,
                &kmer,
                &output.join(format!("{position_name}.dot")),
                &colorer,
                &labeler,
                log,
            )?;
        }
        if settings.write_components_along_genome {
            let output = pictures.join("along_genome");
            fs::create_dir_all(&output)?;
            write_components_along_path(
                graph,
                path.simple_path(),
                &output,
                &colorer,
                &labeler,
                true,
            )?;
        }
        if settings.write_components_along_contigs {
            let output = pictures.join("along_contigs");
            fs::create_dir_all(&output)?;
            write_graph_components_along_contigs(
                pack,
                &self.contigs_to_analyze,
                &output,
                &colorer,
                &labeler,
                log,
            )?;
        }
        if !settings.components_for_genome_pos.is_empty() {
            let root = pictures.join("pos_loc");
            fs::create_dir_all(&root)?;
            for position in settings
                .components_for_genome_pos
                .split([' ', ','])
                .filter(|value| !value.is_empty())
            {
                let genome_pos = position.parse().map_err(|error| {
                    invalid_input(format!(
                        "invalid components_for_genome_pos value {position}: {error}"
                    ))
                })?;
                let Some(kmer) = find_close_kp1mer(pack, genome_pos, pack.k() as usize)? else {
                    writeln!(
                        log,
                        "Failed to find a genome k+1-mer close to position {position} in the graph"
                    )?;
                    continue;
                };
                let output = root.join(position);
                fs::create_dir_all(&output)?;
                write_kmer_component(
                    pack,
                    &kmer,
                    &output.join(format!("{position_name}.dot")),
                    &colorer,
                    &labeler,
                    log,
                )?;
            }
        }
        Ok(())
    }
}

const DEFAULT_EDGE_LENGTH_BOUND: usize =
    ReliableNeighbourhoodFinder::<Graph>::DEFAULT_EDGE_LENGTH_BOUND;
const DEFAULT_MAX_SIZE: usize = ReliableNeighbourhoodFinder::<Graph>::DEFAULT_MAX_SIZE;

fn invalid_input(message: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}

fn numbered_directory(
    folder: &Path,
    group: &str,
    position: &str,
    count: &mut usize,
) -> io::Result<PathBuf> {
    let path = folder.join(group).join(format!("{count:02}_{position}"));
    *count += 1;
    fs::create_dir_all(&path)?;
    Ok(path)
}

pub fn find_genome_mapping_path(genome: &Sequence, pack: &GraphPack) -> MappingPath<EdgeId> {
    find_genome_mapping_path_with_index(genome, &pack.graph, &pack.edge_index, &pack.kmer_mapper)
}

pub fn find_genome_mapping_path_with_index(
    genome: &Sequence,
    graph: &Graph,
    index: &EdgeIndex,
    kmer_mapper: &KmerMapper,
) -> MappingPath<EdgeId> {
    BasicSequenceMapper::new(graph, index, kmer_mapper, true).map_sequence(genome, false)
}

pub fn default_colorer(pack: &GraphPack) -> CompositeGraphColorer<'static> {
    let genome = pack.genome.get_sequence();
    let direct = find_genome_mapping_path(&genome, pack);
    let reverse = find_genome_mapping_path(&genome.reverse_complement(), pack);
    default_colorer_with_paths(
        direct.simple_path().iter().copied(),
        reverse.simple_path().iter().copied(),
    )
}

pub fn collect_contig_positions(
    pack: &GraphPack,
    contigs_for_threading: &Path,
    contigs_to_analyze: &Path,
) -> io::Result<()> {
    let paths: [(&Path, &[u8]); 2] = [
        (contigs_for_threading, b"thr_"),
        (contigs_to_analyze, b"anlz_"),
    ];
    for (path, prefix) in paths {
        if !path.as_os_str().is_empty() && path.try_exists()? {
            fill_pos_from_file(pack, path, prefix, true)?;
        }
    }
    Ok(())
}

pub struct GenomeMappingStat<'a> {
    graph: &'a Graph,
    index: &'a EdgeIndex,
    genome: Sequence,
    k: usize,
}

impl<'a> GenomeMappingStat<'a> {
    pub fn new(graph: &'a Graph, index: &'a EdgeIndex, genome: Sequence, k: usize) -> Self {
        Self {
            graph,
            index,
            genome,
            k,
        }
    }
}

impl AbstractStatCounter for GenomeMappingStat<'_> {
    fn count(&mut self, log: &mut dyn Write) -> io::Result<()> {
        writeln!(log, "Mapping genome")?;
        if self.genome.size() <= self.k {
            return Ok(());
        }

        let mut current: RtSeq = self.genome.start_runtime(self.k + 1);
        current.shift_right_this(0);
        let index = self.index.view(self.graph);
        let mut covered = 0;
        let mut breaks = 0;
        let mut failures = 0;
        let mut previous: Option<(EdgeId, usize)> = None;
        for position in self.k..self.genome.size() {
            current.shift_left_this(self.genome.get(position));
            let (edge, offset) = index.get(&current);
            if edge.is_valid() {
                if let Some((edge_before, offset_before)) = previous
                    && offset_before + 1 < self.graph.edge_length(edge_before)
                    && (edge != edge_before || offset != offset_before + 1)
                {
                    failures += 1;
                }
                previous = Some((edge, offset));
                covered += 1;
            } else if previous.take().is_some() {
                breaks += 1;
            }
        }
        let total = self.genome.size() - self.k;
        let percentage =
            crate::common::io::format_general_float(100.0 * covered as f64 / total as f64);
        writeln!(log, "Genome mapped")?;
        writeln!(log, "Genome mapping results:")?;
        writeln!(
            log,
            "Covered k+1-mers:{covered} of {total} which is {percentage}%"
        )?;
        writeln!(log, "Covered k+1-mers form {} contiguous parts", breaks + 1)?;
        writeln!(log, "Continuity failtures {failures}")
    }
}

pub fn count_stats(pack: &GraphPack, output: &Path, log: &mut dyn Write) -> io::Result<()> {
    writeln!(log, "Counting stats")?;
    let graph = &pack.graph;
    let genome = pack.genome.get_sequence();
    let direct = find_genome_mapping_path(&genome, pack);
    let reverse = find_genome_mapping_path(&genome.reverse_complement(), pack);
    let path1 = direct.simple_path();
    let path2 = reverse.simple_path();

    let mut stats = StatList::default();
    stats.add_stat(Box::new(VertexEdgeStat::new(graph)));
    stats.add_stat(Box::new(BlackEdgesStat::new(
        graph,
        path1,
        path2,
        genome.size(),
    )));
    stats.add_stat(Box::new(NStat::new(graph, path1, 50)));
    stats.add_stat(Box::new(SelfComplementStat::new(graph)));
    stats.add_stat(Box::new(GenomeMappingStat::new(
        graph,
        &pack.edge_index,
        genome,
        pack.k() as usize,
    )));
    stats.add_stat(Box::new(IsolatedEdgesStat::new(
        graph, path1, path2, output,
    )));
    stats.count(log)?;
    writeln!(log, "Stats counted")
}

pub fn write_error_loc(
    graph: &Graph,
    folder: &Path,
    genome_colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
    log: &mut dyn Write,
) -> io::Result<()> {
    writeln!(
        log,
        "Writing error localities for graph to folder {}",
        folder.display()
    )?;
    let all = GraphComponent::whole_graph(graph, "");
    let to_draw = all
        .edge_iter()
        .filter(|&edge| genome_colorer.edge_color(edge) == "black")
        .flat_map(|edge| [graph.edge_start(edge), graph.edge_end(edge)])
        .collect::<BTreeSet<_>>();
    let splitter = standard_splitter(graph, to_draw, DEFAULT_MAX_SIZE, DEFAULT_EDGE_LENGTH_BOUND);
    write_components(graph, folder, splitter, genome_colorer, labeler)?;
    writeln!(
        log,
        "Error localities written written to folder {}",
        folder.display()
    )
}

pub fn write_graph_components_along_genome(
    graph: &Graph,
    labeler: &dyn GraphLabeler,
    folder: &Path,
    direct_path: &[EdgeId],
    reverse_path: &[EdgeId],
    log: &mut dyn Write,
) -> io::Result<()> {
    writeln!(log, "Writing graph components along genome")?;
    fs::create_dir_all(folder)?;
    let colorer =
        default_colorer_with_paths(direct_path.iter().copied(), reverse_path.iter().copied());
    write_components_along_path(graph, direct_path, folder, &colorer, labeler, true)?;
    writeln!(log, "Writing graph components along genome finished")
}

pub fn write_graph_components_along_contigs(
    pack: &GraphPack,
    contigs: &Path,
    folder: &Path,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
    log: &mut dyn Write,
) -> io::Result<()> {
    writeln!(log, "Writing graph components along contigs")?;
    let mut stream = easy_stream(contigs, false, true, FileReadFlags::default())?;
    let mapper = mapper_instance(pack);
    let mut read = SingleRead::default();
    while !stream.eof() {
        stream.read(&mut read)?;
        let name = String::from_utf8_lossy(read.name());
        let mut components = Path::new(name.as_ref()).components();
        if !matches!(components.next(), Some(Component::Normal(_))) || components.next().is_some() {
            return Err(invalid_input(format!(
                "invalid contig name for a diagnostic path: {name}"
            )));
        }
        let output = folder.join(name.as_ref());
        fs::create_dir_all(&output)?;
        let path = mapper.map_sequence(&read.sequence(false), false);
        write_components_along_path(
            &pack.graph,
            path.simple_path(),
            &output,
            colorer,
            labeler,
            true,
        )?;
    }
    stream.close()?;
    writeln!(log, "Writing graph components along contigs finished")
}

pub fn write_kmer_component(
    pack: &GraphPack,
    kmer: &RtSeq,
    file: &Path,
    colorer: &dyn GraphColorer,
    labeler: &dyn GraphLabeler,
    log: &mut dyn Write,
) -> io::Result<()> {
    let graph = &pack.graph;
    let (edge, offset) = pack.edge_index.get(graph, kmer);
    if !edge.is_valid() {
        return writeln!(log, "no such kmer in the graph");
    }
    let vertex = if offset.saturating_mul(2) < graph.edge_length(edge) {
        graph.edge_start(edge)
    } else {
        graph.edge_end(edge)
    };
    let component = vertex_neighborhood(graph, vertex, DEFAULT_MAX_SIZE, DEFAULT_EDGE_LENGTH_BOUND);
    write_labeled_component(&component, file, colorer, labeler)
}

pub fn find_close_kp1mer(
    pack: &GraphPack,
    genome_position: usize,
    k: usize,
) -> io::Result<Option<RtSeq>> {
    const SEARCH_RADIUS: i128 = 200;
    let genome = pack.genome.get_sequence();
    if genome_position >= genome.size() {
        return Err(invalid_input(format!(
            "genome position {genome_position} is outside the reference sequence"
        )));
    }
    let Some(positions) = genome.size().checked_sub(k).filter(|&length| length != 0) else {
        return Ok(None);
    };
    let index = pack.edge_index.view(&pack.graph);
    let substitutions = pack.kmer_mapper.view();
    for distance in 0..SEARCH_RADIUS {
        for step in [-distance, distance] {
            let position = (genome_position as i128 + step).rem_euclid(positions as i128) as usize;
            let kmer = substitutions.substitute(&RtSeq::from_sequence(k + 1, &genome, position));
            if index.contains(&kmer) {
                return Ok(Some(kmer));
            }
        }
    }
    Ok(None)
}

pub fn prepare_for_drawing(
    pack: &mut GraphPack,
    contigs_for_threading: &Path,
    contigs_to_analyze: &Path,
) -> io::Result<()> {
    ensure_debug_info(pack)?;
    collect_contig_positions(pack, contigs_for_threading, contigs_to_analyze)
}

pub fn construct_component_name(file_name: &str, count: usize) -> String {
    format!("{file_name}{count}")
}
