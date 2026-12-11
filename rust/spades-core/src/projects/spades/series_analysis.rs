// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use serde::Deserialize;

use crate::{
    common::{
        assembly_graph::{
            core::graph::{EdgeId, Graph},
            graph_support::{
                basic_edge_conditions::{AlternativesPresenceCondition, EdgeCondition},
                edge_removal::{EdgeRemovalHandler, EdgeRemover},
            },
        },
        io::reads::{
            header_naming::{DEFAULT_CONTIG_PREFIX, make_contig_id_with_length},
            osequencestream::FastaWriter,
            single_read::SingleRead,
        },
        math::xmath::ls,
        modules::simplification::tip_clipper::TipCondition,
        pipeline::{
            assembly_context::AssemblyContext,
            stage::{AssemblyStage, SavesPolicy},
        },
    },
    projects::mts::contig_abundance::{
        Abundance, Profile, ProfileCounter, make_trivial, mean_vector,
    },
};

#[derive(Deserialize)]
pub struct SeriesAnalysisConfig {
    pub k: u32,
    pub sample_cnt: usize,
    pub frag_size: usize,
    pub min_len: usize,
    pub kmer_mult: PathBuf,
    pub bin: String,
    pub bin_prof: PathBuf,
    pub edges_sqn: PathBuf,
    pub edges_mpl: PathBuf,
    pub edge_fragments_mpl: PathBuf,
}

pub type AbundanceVector = Profile<Abundance>;
pub type ContigAbundanceCounter = ProfileCounter<Abundance>;

pub fn l2_norm(profile: &[Abundance]) -> f64 {
    profile
        .iter()
        .map(|&value| f64::from(value * value))
        .sum::<f64>()
        .sqrt()
}

pub fn cosine_sim(first: &[Abundance], second: &[Abundance]) -> f64 {
    first
        .iter()
        .zip(second)
        .map(|(&left, &right)| f64::from(left * right))
        .sum::<f64>()
        / (l2_norm(first) * l2_norm(second))
}

pub struct EdgeAbundance<'a> {
    edge_abundance: BTreeMap<EdgeId, AbundanceVector>,
    abundance_counter: &'a ContigAbundanceCounter,
}

impl<'a> EdgeAbundance<'a> {
    pub fn new(abundance_counter: &'a ContigAbundanceCounter) -> Self {
        Self {
            edge_abundance: BTreeMap::new(),
            abundance_counter,
        }
    }

    pub fn fill(&mut self, graph: &Graph) -> io::Result<()> {
        for edge in graph.canonical_edges() {
            self.handle_add(graph, edge)?;
        }
        Ok(())
    }

    pub fn handle_add(&mut self, graph: &Graph, edge: EdgeId) -> io::Result<()> {
        let sequence = graph.edge_nucls(edge).str();
        if let Some(abundance) = self.abundance_counter.profile(sequence.as_bytes())? {
            self.edge_abundance.insert(edge, abundance);
        }
        Ok(())
    }

    pub fn iter(&self) -> impl Iterator<Item = (EdgeId, &AbundanceVector)> {
        self.edge_abundance
            .iter()
            .map(|(&edge, profile)| (edge, profile))
    }

    pub fn find(&self, edge: EdgeId) -> Option<&AbundanceVector> {
        self.edge_abundance.get(&edge)
    }

    pub fn count(&self, edge: EdgeId) -> usize {
        usize::from(self.edge_abundance.contains_key(&edge))
    }
}

pub struct AggressiveClearing<'a> {
    edge_abundance: &'a EdgeAbundance<'a>,
    base_profile: AbundanceVector,
    similarity_threshold: f64,
    norm_ratio_threshold: f64,
}

impl<'a> AggressiveClearing<'a> {
    pub fn new(
        edge_abundance: &'a EdgeAbundance<'a>,
        base_profile: AbundanceVector,
        similarity_threshold: f64,
        norm_ratio_threshold: f64,
    ) -> Self {
        Self {
            edge_abundance,
            base_profile,
            similarity_threshold,
            norm_ratio_threshold,
        }
    }

    pub fn process_edge(
        &self,
        graph: &mut Graph,
        edge: EdgeId,
        handler: Option<&mut EdgeRemovalHandler<'_>>,
    ) -> bool {
        if !AlternativesPresenceCondition.check(graph, edge) && !TipCondition.check(graph, edge) {
            return false;
        }
        let Some(profile) = self.edge_abundance.find(edge) else {
            return false;
        };
        let norm_ratio = l2_norm(profile) / l2_norm(&self.base_profile);
        let similarity = cosine_sim(profile, &self.base_profile);
        if ls(norm_ratio, self.norm_ratio_threshold) || ls(similarity, self.similarity_threshold) {
            EdgeRemover::new(graph, handler).delete_edge(edge);
            return true;
        }
        false
    }
}

pub fn infer_abundance(
    bin_profiles: &Path,
    bin_id: &str,
    sample_count: usize,
) -> io::Result<Option<AbundanceVector>> {
    let mut abundances = Vec::new();
    for line in BufReader::new(File::open(bin_profiles)?).lines() {
        let line = line?;
        let mut fields = line.split_whitespace();
        if fields.next() != Some(bin_id) {
            continue;
        }
        let abundance: AbundanceVector = fields
            .take(sample_count)
            .map(|value| {
                value
                    .parse()
                    .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))
            })
            .collect::<io::Result<_>>()?;
        if abundance.len() != sample_count {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "short bin abundance profile",
            ));
        }
        abundances.push(abundance);
    }
    Ok(mean_vector(&abundances))
}

pub fn print_edge_fragment_profiles(
    graph: &Graph,
    abundance_counter: &ContigAbundanceCounter,
    split_length: usize,
    min_len: usize,
    output: &mut impl Write,
) -> io::Result<()> {
    if split_length == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "edge fragment size is zero",
        ));
    }
    for edge in graph.canonical_edges() {
        let sequence = graph.edge_nucls(edge).str();
        let full_contig = SingleRead::with_name(
            edge.int_id().to_string().into_bytes(),
            sequence.into_bytes(),
            (0, 0),
            true,
        )?;
        for start in (0..full_contig.size()).step_by(split_length) {
            if full_contig.size() - start < min_len {
                break;
            }
            let end = start.saturating_add(split_length).min(full_contig.size());
            let fragment = full_contig.substr(start, end, true)?;
            if let Some(profile) = abundance_counter.profile(fragment.get_sequence_string())? {
                output.write_all(fragment.name())?;
                write!(output, " {} ", fragment.size())?;
                for value in profile {
                    write!(
                        output,
                        "{} ",
                        crate::common::io::graph::cigar::format_gfa_float(value)
                    )?;
                }
                writeln!(output)?;
            }
        }
    }
    Ok(())
}

pub struct SeriesAnalysis {
    config_path: PathBuf,
}

impl SeriesAnalysis {
    pub fn new(config_path: PathBuf) -> Self {
        Self { config_path }
    }

    pub fn execute(&self, graph: &Graph) -> io::Result<()> {
        let config: SeriesAnalysisConfig =
            serde_yaml::from_reader(BufReader::new(File::open(&self.config_path)?))
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        let counter = make_trivial::<Abundance>(config.k, &config.kmer_mult, config.sample_cnt)?;
        if !config.edges_sqn.as_os_str().is_empty() {
            let mut output = BufWriter::new(File::create(&config.edges_sqn)?);
            for edge in graph.canonical_edges() {
                let seq = graph.edge_nucls(edge).str();
                let name = make_contig_id_with_length(
                    edge.int_id() as usize,
                    seq.len(),
                    DEFAULT_CONTIG_PREFIX,
                );
                FastaWriter::write_named(&mut output, name.as_bytes(), seq.as_bytes())?;
            }
            output.flush()?;
        }
        if !config.edges_mpl.as_os_str().is_empty() {
            let mut output = BufWriter::new(File::create(&config.edges_mpl)?);
            print_edge_fragment_profiles(graph, &counter, usize::MAX, config.min_len, &mut output)?;
            output.flush()?;
        }
        if !config.edge_fragments_mpl.as_os_str().is_empty() {
            let mut output = BufWriter::new(File::create(&config.edge_fragments_mpl)?);
            print_edge_fragment_profiles(
                graph,
                &counter,
                config.frag_size,
                config.min_len,
                &mut output,
            )?;
            output.flush()?;
        }
        Ok(())
    }
}

impl AssemblyStage<AssemblyContext> for SeriesAnalysis {
    fn name(&self) -> &str {
        "Series Analysis"
    }

    fn id(&self) -> &str {
        "series_analysis"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        self.execute(&context.pack.graph)
    }
}
