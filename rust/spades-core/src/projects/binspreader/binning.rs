// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cmp::{Ordering, Reverse},
    collections::{BTreeMap, BTreeSet},
    fmt,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};

use crate::common::{
    assembly_graph::core::{
        coverage::CoverageIndex,
        graph::{EdgeId, Graph, GraphView},
    },
    io::utils::id_mapper::IdMapper,
    math::xmath,
};

use super::{binning_assignment_strategy::BinningAssignmentStrategy, format_number, id_map::IdMap};

pub type BinId = usize;
pub type ScaffoldId = usize;
pub type ScaffoldPath = BTreeSet<EdgeId>;
pub type Scaffold = (String, ScaffoldPath);
pub type EdgeBinning = BTreeSet<BinId>;
pub type SoftBinsAssignment = IdMap<EdgeLabels, EdgeId>;

pub const UNBINNED: BinId = BinId::MAX;
pub const SPECIAL_UNBINNED: BinId = 0;
const UNBINNED_ID: &str = "0";

#[derive(Clone, Copy, Default)]
pub struct OutputOptions {
    pub cami: bool,
    pub emit_zero_bin: bool,
    pub tall_multi: bool,
}

#[derive(Clone, Default)]
pub struct LabelProbabilities {
    size: usize,
    entries: BTreeMap<BinId, f64>,
}

impl LabelProbabilities {
    pub fn new(size: usize) -> Self {
        Self {
            size,
            ..Self::default()
        }
    }

    pub fn size(&self) -> usize {
        self.size
    }

    pub fn non_zeros(&self) -> usize {
        self.entries.len()
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = (BinId, f64)> + '_ {
        self.entries.iter().map(|(&id, &value)| (id, value))
    }

    pub fn get(&self, id: BinId) -> f64 {
        assert!(id < self.size);
        self.entries.get(&id).copied().unwrap_or_default()
    }

    pub fn set(&mut self, id: BinId, weight: f64) {
        assert!(id < self.size);
        self.entries.insert(id, weight);
    }

    pub fn add(&mut self, id: BinId, weight: f64) {
        assert!(id < self.size);
        *self.entries.entry(id).or_default() += weight;
    }

    pub fn scale(&mut self, coefficient: f64) {
        for weight in self.entries.values_mut() {
            *weight *= coefficient;
        }
    }

    pub fn retain(&mut self, keep: impl Fn(f64) -> bool) {
        self.entries.retain(|_, value| keep(*value));
    }

    pub fn sum(&self) -> f64 {
        self.entries.values().sum()
    }
}

#[derive(Clone, Default)]
pub struct EdgeLabels {
    pub e: EdgeId,
    pub is_binned: bool,
    pub is_repetitive: bool,
    pub labels_probabilities: LabelProbabilities,
}

impl EdgeLabels {
    pub fn new(edge: EdgeId, binning: &Binning<'_>, is_long: bool, use_unbinned_bin: bool) -> Self {
        let bins = binning.edges_binning.get(&edge);
        let mut probabilities = LabelProbabilities::new(binning.bins().len());
        let mut is_repetitive = false;
        if let Some(bins) = bins {
            for &bin in bins {
                assert_ne!(bin, UNBINNED);
                probabilities.set(bin, 1.0 / bins.len() as f64);
            }
            is_repetitive = binning.edges_multiplicity[&edge] > 1;
        } else if use_unbinned_bin && is_long {
            probabilities.set(SPECIAL_UNBINNED, 1.0);
        }
        Self {
            e: edge,
            is_binned: bins.is_some(),
            is_repetitive,
            labels_probabilities: probabilities,
        }
    }
}

impl fmt::Display for EdgeLabels {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            output,
            "{}\tnz: {}",
            u8::from(self.is_binned),
            self.labels_probabilities.non_zeros()
        )?;
        for (index, probability) in self.labels_probabilities.iter() {
            write!(output, "\t{index}:{}", format_number(probability, 6))?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Default)]
pub struct BinCovStats {
    pub mean_cov: f64,
    pub sd_cov: f64,
    pub m2_cov: f64,
    pub len: f64,
}

pub struct Binning<'a> {
    graph: GraphView<'a>,
    sample_id: String,
    scaffolds_binning: BTreeMap<ScaffoldId, BinId>,
    scaffolds_bin_weights: BTreeMap<ScaffoldId, LabelProbabilities>,
    scaffolds_paths: Vec<Scaffold>,
    scaffolds: BTreeMap<String, ScaffoldId>,
    bins: BTreeMap<String, BinId>,
    bin_labels: BTreeMap<BinId, String>,
    bin_cov_stats: Vec<BinCovStats>,
    pub(crate) edges_binning: BTreeMap<EdgeId, EdgeBinning>,
    pub(crate) unbinned_edges: BTreeSet<EdgeId>,
    edges_multiplicity: BTreeMap<EdgeId, usize>,
}

impl<'a> Binning<'a> {
    pub fn new(graph: &'a Graph) -> Self {
        Self {
            graph: graph.view(),
            sample_id: String::new(),
            scaffolds_binning: BTreeMap::new(),
            scaffolds_bin_weights: BTreeMap::new(),
            scaffolds_paths: Vec::new(),
            scaffolds: BTreeMap::new(),
            bins: BTreeMap::new(),
            bin_labels: BTreeMap::new(),
            bin_cov_stats: Vec::new(),
            edges_binning: BTreeMap::new(),
            unbinned_edges: BTreeSet::new(),
            edges_multiplicity: BTreeMap::new(),
        }
    }

    pub fn init_scaffolds(&mut self, paths: Vec<Scaffold>) {
        self.scaffolds.clear();
        for (index, (name, _)) in paths.iter().enumerate() {
            self.scaffolds.entry(name.clone()).or_insert(index);
        }
        self.scaffolds_paths = paths;
    }

    pub fn graph(&self) -> GraphView<'a> {
        self.graph
    }
    pub fn edges_binning(&self) -> &BTreeMap<EdgeId, EdgeBinning> {
        &self.edges_binning
    }
    pub fn unbinned_edges(&self) -> &BTreeSet<EdgeId> {
        &self.unbinned_edges
    }
    pub fn bins(&self) -> &BTreeMap<String, BinId> {
        &self.bins
    }
    pub fn bin_labels(&self) -> &BTreeMap<BinId, String> {
        &self.bin_labels
    }
    pub fn multiplicities(&self) -> &BTreeMap<EdgeId, usize> {
        &self.edges_multiplicity
    }

    fn scaffolds_to_edges(&mut self) {
        self.edges_binning.clear();
        self.edges_multiplicity.clear();
        self.unbinned_edges.clear();
        for (&scaffold, &bin) in &self.scaffolds_binning {
            for &edge in &self.scaffolds_paths[scaffold].1 {
                for strand in [edge, self.graph.conjugate_edge(edge)] {
                    if bin != UNBINNED {
                        self.edges_binning.entry(strand).or_default().insert(bin);
                    }
                    *self.edges_multiplicity.entry(strand).or_default() += 1;
                }
            }
        }
        for edge in self.graph.edges() {
            if !self.edges_binning.contains_key(&edge) {
                self.unbinned_edges.insert(edge);
                self.unbinned_edges.insert(self.graph.conjugate_edge(edge));
            }
        }

        self.bin_cov_stats = vec![BinCovStats::default(); self.bins.len()];
        for edge in self.graph.canonical_edges() {
            let Some(bins) = self.edges_binning.get(&edge) else {
                continue;
            };
            if self.edges_multiplicity[&edge] > 1 {
                continue;
            }

            assert_eq!(bins.len(), 1);
            let stats = &mut self.bin_cov_stats[*bins.first().expect("assigned bin")];
            let cov = CoverageIndex.raw_coverage(&self.graph, edge) as f64;
            stats.mean_cov += cov;
            stats.len += self.graph.edge_length(edge) as f64;
            stats.m2_cov += cov * CoverageIndex.coverage(&self.graph, edge);
        }
        for stats in &mut self.bin_cov_stats {
            stats.mean_cov /= stats.len;
            stats.m2_cov /= stats.len;
            stats.sd_cov = (stats.m2_cov - stats.mean_cov * stats.mean_cov).sqrt();
        }
    }

    pub fn load_binning(
        &mut self,
        path: &Path,
        cami: bool,
        use_unbinned_bin: bool,
    ) -> io::Result<()> {
        self.scaffolds_binning.clear();
        self.bins.clear();
        self.bin_labels.clear();
        self.sample_id.clear();
        let mut lines = BufReader::new(File::open(path)?).lines();
        let mut sequence_column = 0;
        let mut bin_column = 1;
        if cami {
            let mut has_header = false;
            for line in lines.by_ref() {
                let line = line?;
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }
                if line.to_ascii_lowercase().starts_with("@sampleid:") {
                    self.sample_id = line["@sampleid:".len()..].to_owned();
                } else if line.starts_with("@@") {
                    let columns: Vec<_> = tab_fields(&line).collect();
                    sequence_column = columns
                        .iter()
                        .position(|&x| x == "@@SEQUENCEID")
                        .ok_or_else(|| invalid_binning("missing @@SEQUENCEID column"))?;
                    bin_column = columns
                        .iter()
                        .position(|&x| x == "BINID")
                        .ok_or_else(|| invalid_binning("missing BINID column"))?;
                    has_header = true;
                    break;
                } else if !line.starts_with('@') {
                    return Err(invalid_binning("invalid CAMI bioboxes input format"));
                }
            }
            if self.sample_id.is_empty() || !has_header {
                return Err(invalid_binning(
                    "CAMI binning requires a sample ID and header",
                ));
            }
            eprintln!("Sample ID: {}", self.sample_id);
        }

        let unbinned = if use_unbinned_bin {
            SPECIAL_UNBINNED
        } else {
            UNBINNED
        };
        let mut next_bin = usize::from(use_unbinned_bin);
        for line in lines {
            let line = line?;
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let columns: Vec<_> = tab_fields(&line).collect();
            if columns.len() <= sequence_column.max(bin_column) || (!cami && columns.len() != 2) {
                return Err(invalid_binning("invalid binning assignment row"));
            }

            let scaffold_name = columns[sequence_column];
            let bin_name = columns[bin_column];
            let bin = if bin_name == UNBINNED_ID {
                unbinned
            } else if let Some(&known) = self.bins.get(bin_name) {
                known
            } else {
                let bin = next_bin;
                next_bin += 1;
                self.bin_labels.insert(bin, bin_name.to_owned());
                self.bins.insert(bin_name.to_owned(), bin);
                bin
            };

            if let Some(&scaffold) = self.scaffolds.get(scaffold_name) {
                self.scaffolds_binning.insert(scaffold, bin);
            } else {
                eprintln!("Unknown scaffold: {scaffold_name}");
            }
        }
        if use_unbinned_bin {
            self.bins.insert(UNBINNED_ID.to_owned(), SPECIAL_UNBINNED);
            self.bin_labels
                .insert(SPECIAL_UNBINNED, UNBINNED_ID.to_owned());
        }
        self.scaffolds_to_edges();
        Ok(())
    }

    pub fn assign_edge_bins(
        &mut self,
        soft: &SoftBinsAssignment,
        strategy: &dyn BinningAssignmentStrategy,
    ) {
        strategy.assign_edge_bins(soft, self);
    }

    pub fn assign_bins(
        &mut self,
        soft: &SoftBinsAssignment,
        strategy: &dyn BinningAssignmentStrategy,
    ) {
        self.assign_edge_bins(soft, strategy);
        for (index, (_, path)) in self.scaffolds_paths.iter().enumerate() {
            let edges: Vec<_> = path.iter().copied().collect();
            let weights = strategy.assign_scaffold_bins(&edges, soft, self);
            self.scaffolds_bin_weights.insert(index, weights);
        }
    }

    pub fn write_to_binning_file(
        &self,
        prefix: &Path,
        options: OutputOptions,
        labels: &SoftBinsAssignment,
        strategy: &dyn BinningAssignmentStrategy,
        names: &IdMapper<String>,
    ) -> io::Result<()> {
        let graph = self.graph;
        let mut output = BufWriter::new(File::create(prefix.join("binning.tsv"))?);
        let mut bins = BufWriter::new(File::create(prefix.join("bin_stats.tsv"))?);
        let mut weights = BufWriter::new(File::create(prefix.join("bin_weights.tsv"))?);
        let mut edges = BufWriter::new(File::create(prefix.join("edge_weights.tsv"))?);

        let mut scaffolds: Vec<_> = self
            .scaffolds_paths
            .iter()
            .enumerate()
            .map(|(index, (_, path))| {
                let length = graph.k() as usize
                    + path
                        .iter()
                        .map(|&edge| graph.edge_length(edge))
                        .sum::<usize>();
                (Reverse(length), index)
            })
            .collect();
        scaffolds.sort_unstable();
        if options.cami {
            writeln!(
                output,
                "@Version:0.9.0\n@SAMPLEID:{}\n@@SEQUENCEID\tBINID",
                self.sample_id
            )?;
        }
        for (_, index) in scaffolds {
            let name = &self.scaffolds_paths[index].0;
            let bins_weights = &self.scaffolds_bin_weights[&index];
            let assignment = strategy.choose_major_bins(bins_weights, labels, self);
            if assignment
                .first()
                .is_none_or(|id| self.bin_labels[id] == UNBINNED_ID)
            {
                if options.emit_zero_bin {
                    writeln!(output, "{name}\t{UNBINNED_ID}")?;
                }
            } else if options.tall_multi {
                for id in assignment {
                    writeln!(output, "{name}\t{}", self.bin_labels[&id])?;
                }
            } else {
                write!(output, "{name}")?;
                for id in assignment {
                    write!(output, "\t{}", self.bin_labels[&id])?;
                }
                writeln!(output)?;
            }
            write!(weights, "{name}\t")?;
            self.write_weights(&mut weights, bins_weights, 6)?;
        }

        writeln!(
            edges,
            "# edge_id\tinternal_edge_id\tlength\tcoverage\tbinned\twas_binned\trepetitive\tedge probs"
        )?;
        for edge in graph.canonical_edges() {
            let label = labels.at(edge);
            write!(
                edges,
                "{}\t{edge}\t{}\t{}\t{}\t{}\t{}\t",
                names[edge.int_id() as usize],
                graph.edge_length(edge) + graph.k() as usize,
                format_number(CoverageIndex.coverage(&graph, edge), 3),
                u8::from(!self.unbinned_edges.contains(&edge)),
                u8::from(label.is_binned),
                u8::from(label.is_repetitive),
            )?;
            self.write_weights(&mut edges, &label.labels_probabilities, 3)?;
        }

        writeln!(bins, "bin\tcoverage mean\tcov sd\tbin length\tcoverage m^2")?;
        for (index, stats) in self.bin_cov_stats.iter().enumerate() {
            writeln!(
                bins,
                "{}\t{}\t{}\t{}\t{}",
                self.bin_labels[&index],
                format_number(stats.mean_cov, 6),
                format_number(stats.sd_cov, 6),
                format_number(stats.len, 6),
                format_number(stats.m2_cov, 6),
            )?;
        }
        output.flush()?;
        bins.flush()?;
        weights.flush()?;
        edges.flush()
    }

    fn write_weights(
        &self,
        output: &mut impl Write,
        weights: &LabelProbabilities,
        precision: usize,
    ) -> io::Result<()> {
        write!(output, "nz: {}", weights.non_zeros())?;
        let mut ordered: Vec<_> = weights.iter().collect();
        ordered.sort_by(weight_order);
        for (id, weight) in ordered {
            write!(
                output,
                "\t{}:{}",
                self.bin_labels[&id],
                format_number(weight, precision)
            )?;
        }
        writeln!(output)
    }

    pub fn bin_distance(&self, soft: &SoftBinsAssignment, edges: bool) -> Vec<Vec<f64>> {
        let n = self.bins.len();
        let mut columns = vec![BTreeMap::new(); n];
        if edges {
            for (row, edge) in self.graph.canonical_edges().enumerate() {
                for (id, weight) in soft.at(edge).labels_probabilities.iter() {
                    columns[id].insert(row, weight);
                }
            }
        } else {
            for (row, weights) in self.scaffolds_bin_weights.values().enumerate() {
                for (id, weight) in weights.iter() {
                    columns[id].insert(row, weight);
                }
            }
        }

        let mut distance = vec![vec![0.0; n]; n];
        for i in 0..n {
            distance[i][i] = 1.0;
            for j in i + 1..n {
                let score = p_jaccard(&columns[i], &columns[j]);
                distance[i][j] = score;
                distance[j][i] = score;
            }
        }
        distance
    }
}

fn tab_fields(line: &str) -> impl Iterator<Item = &str> {
    line.split('\t').map(|field| field.trim_matches(' '))
}

fn invalid_binning(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

pub(super) fn weight_order(lhs: &(BinId, f64), rhs: &(BinId, f64)) -> Ordering {
    if xmath::eq(rhs.1, lhs.1) {
        lhs.0.cmp(&rhs.0)
    } else {
        rhs.1.total_cmp(&lhs.1)
    }
}

pub fn w_jaccard(lhs: &BTreeMap<usize, f64>, rhs: &BTreeMap<usize, f64>) -> f64 {
    let sl: f64 = lhs.values().sum();
    let sr: f64 = rhs.values().sum();
    let cap: f64 = lhs
        .iter()
        .filter_map(|(id, x)| rhs.get(id).map(|y| x * y))
        .sum();
    cap / (sl + sr - cap)
}

fn p_jaccard(lhs: &BTreeMap<usize, f64>, rhs: &BTreeMap<usize, f64>) -> f64 {
    let positions: BTreeSet<_> = lhs.keys().chain(rhs.keys()).copied().collect();
    lhs.iter()
        .filter_map(|(id, &x)| {
            let &y = rhs.get(id)?;
            if x * y <= 0.0 {
                return None;
            }
            let total: f64 = positions
                .iter()
                .map(|position| {
                    let l = lhs.get(position).copied().unwrap_or(0.0);
                    let r = rhs.get(position).copied().unwrap_or(0.0);
                    (l * y).max(r * x)
                })
                .sum();
            Some(x * y / total)
        })
        .sum()
}

impl fmt::Display for Binning<'_> {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        let graph = self.graph;
        let length: usize = graph.edges().map(|edge| graph.edge_length(edge)).sum();
        let unbinned: usize = self
            .unbinned_edges
            .iter()
            .map(|&edge| graph.edge_length(edge))
            .sum();
        writeln!(output, "Total bins: {}", self.bins.len())?;
        writeln!(
            output,
            "Total edges: {}, binned: {}, unbinned: {} ({}%)",
            graph.e_size(),
            self.edges_binning.len(),
            self.unbinned_edges.len(),
            format_number(
                self.unbinned_edges.len() as f64 / graph.e_size() as f64 * 100.0,
                6
            ),
        )?;
        writeln!(output, "Sum edge length: {length}")?;
        write!(
            output,
            "Unbinned edges sum length: {unbinned} ({}%)",
            format_number(unbinned as f64 / length as f64 * 100.0, 6),
        )
    }
}

pub struct LabelInitializer<'a> {
    graph: &'a Graph,
    length_threshold: usize,
    unbinned_bin: bool,
}

impl<'a> LabelInitializer<'a> {
    pub fn new(graph: &'a Graph, length_threshold: usize, unbinned_bin: bool) -> Self {
        Self {
            graph,
            length_threshold,
            unbinned_bin,
        }
    }

    pub fn init_labels(&self, binning: &Binning<'_>) -> SoftBinsAssignment {
        let mut state = SoftBinsAssignment::new(self.graph.max_eid() as usize);
        for edge in self.graph.canonical_edges() {
            let labels = EdgeLabels::new(
                edge,
                binning,
                self.graph.edge_length(edge) >= self.length_threshold,
                self.unbinned_bin,
            );
            state.emplace(edge, labels.clone());
            state.emplace(self.graph.conjugate_edge(edge), labels);
        }
        state
    }
}
