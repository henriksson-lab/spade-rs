// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet},
    fmt,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use crate::common::{
    alignment::striped_smith_waterman::{Aligner, Alignment},
    io::{
        dataset_support::dataset_readers::single_easy_reader,
        reads::{file_read_flags::FileReadFlags, single_read::SingleRead},
    },
    library::library_fwd::LibraryType,
    math::xmath::{eq, gr},
    pipeline::{
        assembly_context::AssemblyContext,
        stage::{AssemblyStage, SavesPolicy},
    },
    sequence::range::Range,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum VariationType {
    Mismatch,
    Insertion,
    Deletion,
}

#[derive(Clone)]
struct Variation {
    position: usize,
    new_base: u8,
    length: usize,
    kind: VariationType,
    coverage: f64,
}

impl Variation {
    fn new(
        position: usize,
        new_base: u8,
        length: usize,
        kind: VariationType,
        coverage: f64,
    ) -> Self {
        Self {
            position,
            new_base,
            length,
            kind,
            coverage,
        }
    }

    fn key(&self) -> (usize, u8) {
        (self.position, self.new_base)
    }

    fn same_variant(&self, other: &Self) -> bool {
        self.key() == other.key() && self.kind == other.kind
    }
}

struct Stats {
    lineage: String,
    matches: usize,
    mismatches: usize,
    found_variations: Vec<Variation>,
}

impl fmt::Display for Stats {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            output,
            "{}: Matches - {}, Mismatches - {}",
            self.lineage, self.matches, self.mismatches
        )
    }
}

type BaseCoverages = Vec<BTreeMap<u8, f64>>;

fn make_variation(value: &str) -> io::Result<Variation> {
    let bytes = value.as_bytes();
    if bytes.len() < 3 || !value.is_ascii() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid mutation in lineage matrix",
        ));
    }
    let position = value[1..bytes.len() - 1]
        .parse()
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    Ok(Variation::new(
        position,
        bytes[bytes.len() - 1],
        1,
        VariationType::Mismatch,
        0.0,
    ))
}

fn is_aligned(ranges: &[Range], position: usize) -> bool {
    ranges
        .iter()
        .any(|range| range.start_pos <= position && position <= range.end_pos)
}

fn read_matrix(
    path: &Path,
    imperfect_alignment_union: &[Range],
) -> io::Result<BTreeMap<String, Vec<Variation>>> {
    let mut input = BufReader::new(File::open(path)?);
    let mut header = String::new();
    input.read_line(&mut header)?;
    let columns: Vec<_> = header.trim_end().split(',').collect();
    let mut result = BTreeMap::<String, Vec<Variation>>::new();
    for line in input.lines() {
        let line = line?;
        let mut fields = line.split(',');
        let lineage = fields.next().unwrap_or_default();
        for (index, value) in fields.enumerate() {
            if value == "1.0" {
                let column = columns.get(index + 1).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "lineage matrix row exceeds header",
                    )
                })?;
                let variation = make_variation(column)?;
                if is_aligned(imperfect_alignment_union, variation.position) {
                    result
                        .entry(lineage.to_owned())
                        .or_default()
                        .push(variation);
                }
            }
        }
    }
    Ok(result)
}

fn merge_intervals(mut intervals: Vec<Range>) -> Vec<Range> {
    intervals.sort_unstable();
    let mut merged: Vec<Range> = Vec::new();
    for range in intervals {
        if let Some(last) = merged.last_mut().filter(|last| range.intersect(last)) {
            last.end_pos = last.end_pos.max(range.end_pos);
        } else {
            merged.push(range);
        }
    }
    merged
}

fn evaluate_snps(
    variation_vector: &[Variation],
    matrix: BTreeMap<String, Vec<Variation>>,
) -> Vec<Stats> {
    matrix
        .into_iter()
        .map(|(lineage, variants)| {
            let count = variants.len();
            let found_variations: Vec<_> = variants
                .into_iter()
                .filter_map(|mut variant| {
                    let observed = variation_vector
                        .iter()
                        .rev()
                        .find(|observed| variant.same_variant(observed))?;
                    variant.coverage = observed.coverage;
                    Some(variant)
                })
                .collect();
            Stats {
                lineage,
                matches: found_variations.len(),
                mismatches: count - found_variations.len(),
                found_variations,
            }
        })
        .collect()
}

fn select_lineages(stats: Vec<Stats>) -> Vec<Stats> {
    let mut curated_lineages = Vec::new();
    let mut used_variations = BTreeSet::new();
    for counts in stats {
        if counts.matches < counts.mismatches {
            continue;
        }
        let new_variations: Vec<_> = counts
            .found_variations
            .iter()
            .map(Variation::key)
            .filter(|key| !used_variations.contains(key))
            .collect();
        if new_variations.len() > 5 {
            used_variations.extend(new_variations);
            curated_lineages.push(counts);
        }
    }
    curated_lineages
}

fn assign_relative_coverages(
    curated_lineages: &[Stats],
    alpha_coverages: &[f64],
    meaningful_coverages: &BaseCoverages,
) -> BTreeMap<String, f64> {
    let meaningful_ratios: BaseCoverages = meaningful_coverages
        .iter()
        .map(|coverages| {
            let sum = coverages.values().sum::<f64>();
            if eq(sum, 0.0) {
                BTreeMap::new()
            } else {
                coverages
                    .iter()
                    .map(|(&base, &value)| (base, value / sum))
                    .collect()
            }
        })
        .collect();

    let mut total_strains = curated_lineages.len();
    let mut alpha_coverage = 0.0;
    if !alpha_coverages.is_empty() {
        alpha_coverage =
            alpha_coverages.iter().sum::<f64>() / f64::from(alpha_coverages.len() as f32);
        total_strains += 1;
    }
    let ratio = |position: usize, new_base: u8| {
        meaningful_ratios
            .get(position)
            .and_then(|row| row.get(&new_base))
            .copied()
            .unwrap_or_default()
    };
    let mut coverages = BTreeMap::<String, Vec<f64>>::new();
    for lineage in curated_lineages {
        for variant in &lineage.found_variations {
            let found = curated_lineages.iter().any(|other| {
                other.lineage != lineage.lineage
                    && other
                        .found_variations
                        .iter()
                        .any(|other| variant.same_variant(other))
            });
            if !found {
                let proportion = ratio(variant.position, variant.new_base);
                if total_strains <= 1 || !eq(proportion, 1.0) {
                    coverages
                        .entry(lineage.lineage.clone())
                        .or_default()
                        .push(proportion);
                }
            }
        }
    }
    if gr(alpha_coverage, 0.0) && meaningful_ratios.len() > 3037 {
        coverages
            .entry("A".to_owned())
            .or_default()
            .push(ratio(3037, b'C'));
    }
    let mut average_coverages: BTreeMap<_, _> = coverages
        .into_iter()
        .map(|(lineage, values)| (lineage, values.iter().sum::<f64>() / values.len() as f64))
        .collect();
    let total = average_coverages.values().sum::<f64>();
    for value in average_coverages.values_mut() {
        *value = *value / total * 100.0;
    }
    average_coverages
}

struct AlignmentEvidence {
    variations: Vec<Variation>,
    perfect: Vec<Range>,
    imperfect: Vec<Range>,
    alpha_coverages: Vec<f64>,
    meaningful_coverages: BaseCoverages,
}

impl AlignmentEvidence {
    fn new(reference_length: usize) -> Self {
        Self {
            variations: Vec::new(),
            perfect: Vec::new(),
            imperfect: Vec::new(),
            alpha_coverages: Vec::new(),
            meaningful_coverages: vec![BTreeMap::new(); reference_length + 1],
        }
    }

    fn add_alignment(
        &mut self,
        alignment: &Alignment,
        reference: &[u8],
        query: &[u8],
        total: usize,
        coverage: f64,
    ) {
        let cigar = alignment.cigar();
        let Some((&first, &last)) = cigar.first().zip(cigar.last()) else {
            return;
        };
        let Some((mut query_pos, query_end, mut ref_pos, ref_end)) = alignment.positions() else {
            return;
        };
        let first_clip = if first & 15 == 4 {
            (first >> 4) as usize
        } else {
            0
        };
        let last_clip = if last & 15 == 4 {
            (last >> 4) as usize
        } else {
            0
        };
        if alignment.score() < 30 || first_clip > 10 || last_clip > 10 {
            return;
        }

        let mut current = 0;
        for (offset, &base) in query.iter().take(first_clip).enumerate() {
            if let Some(position) = (ref_pos + offset).checked_sub(first_clip)
                && let Some(row) = self.meaningful_coverages.get_mut(position + 1)
            {
                *row.entry(base).or_default() += coverage;
                current += 1;
            }
        }
        for &block in cigar {
            if current >= total {
                break;
            }
            let length = (block >> 4) as usize;
            if length == 0 {
                continue;
            }
            match block & 15 {
                operation @ (7 | 8) => {
                    let Some(ref_bases) = reference.get(ref_pos..ref_pos + length) else {
                        return;
                    };
                    let Some(query_bases) = query.get(query_pos..query_pos + length) else {
                        return;
                    };
                    let range = Range::new(ref_pos, ref_pos + length - 1);
                    self.imperfect.push(range);
                    if operation == 7 {
                        self.perfect.push(range);
                        if length > 140 {
                            self.alpha_coverages.push(coverage);
                        }
                    }
                    for (offset, (&ref_base, &query_base)) in ref_bases
                        .iter()
                        .zip(query_bases)
                        .enumerate()
                        .take(total - current)
                    {
                        let position = ref_pos + offset + 1;
                        let base = if operation == 7 { ref_base } else { query_base };
                        if operation == 8 {
                            self.variations.push(Variation::new(
                                position,
                                base,
                                1,
                                VariationType::Mismatch,
                                coverage,
                            ));
                        }
                        *self.meaningful_coverages[position].entry(base).or_default() += coverage;
                        current += 1;
                    }
                    ref_pos += length;
                    query_pos += length;
                }
                1 => {
                    let Some(&base) = query.get(query_pos) else {
                        return;
                    };
                    self.variations.push(Variation::new(
                        ref_pos + 1,
                        base,
                        length,
                        VariationType::Insertion,
                        coverage,
                    ));
                    query_pos += length;
                    current += length;
                }
                2 => {
                    let Some(&base) = reference.get(ref_pos) else {
                        return;
                    };
                    self.variations.push(Variation::new(
                        ref_pos + 1,
                        base,
                        length,
                        VariationType::Deletion,
                        coverage,
                    ));
                    self.imperfect
                        .push(Range::new(ref_pos, ref_pos + length - 1));
                    ref_pos += length;
                }
                _ => {}
            }
        }
        if current < total {
            for offset in 0..last_clip {
                let Some(&base) = query.get(query_end + offset) else {
                    break;
                };
                if let Some(row) = self.meaningful_coverages.get_mut(ref_end + offset + 1) {
                    *row.entry(base).or_default() += coverage;
                }
            }
        }
    }
}

pub struct WastewaterDisentangle {
    matrix: PathBuf,
}

impl WastewaterDisentangle {
    pub fn new(matrix: PathBuf) -> Self {
        Self { matrix }
    }

    pub fn execute(&self, context: &AssemblyContext) -> io::Result<()> {
        let graph = &context.pack.graph;
        let mut reference = SingleRead::default();
        for lib in context.launch.dataset.reads.libraries() {
            if lib.library_type() == LibraryType::TrustedContigs {
                let mut stream =
                    single_easy_reader(lib, false, false, true, FileReadFlags::default())?;
                if !stream.eof() {
                    stream.read(&mut reference)?;
                }
            }
        }
        let reference = reference.get_sequence_string();
        if reference.is_empty() {
            eprintln!("Reference was not provided");
            return Ok(());
        }
        let aligner = Aligner::new(reference, 2, 5, 10, 5)?;
        let mut evidence = AlignmentEvidence::new(reference.len());
        let (mut forward_alignment, mut reverse_alignment) =
            (Alignment::default(), Alignment::default());

        for edge in graph.edges() {
            let coverage = graph.coverage(edge);
            if coverage < 20.0 {
                continue;
            }
            let conjugate = graph.conjugate_edge(edge);
            let forward = graph.edge_nucls(edge).str();
            let reverse = graph.edge_nucls(conjugate).str();
            aligner.align(forward.as_bytes(), &mut forward_alignment)?;
            aligner.align(reverse.as_bytes(), &mut reverse_alignment)?;
            let (query, selected, alignment) =
                if forward_alignment.score() > reverse_alignment.score() {
                    (forward.as_bytes(), edge, &forward_alignment)
                } else {
                    (reverse.as_bytes(), conjugate, &reverse_alignment)
                };
            let total = if graph.outgoing_edge_count(graph.edge_end(selected)) == 0 {
                query.len()
            } else {
                query.len().saturating_sub(graph.k() as usize)
            };
            evidence.add_alignment(alignment, reference, query, total, coverage);
        }

        let perfect = merge_intervals(evidence.perfect);
        let imperfect = merge_intervals(evidence.imperfect);
        let covered_perfect: usize = perfect.iter().map(|range| range.size() + 1).sum();
        let covered_imperfect: usize = imperfect.iter().map(|range| range.size() + 1).sum();
        if covered_imperfect.saturating_sub(covered_perfect) >= 4 {
            evidence.alpha_coverages.clear();
        }

        evidence.variations.sort_by_key(Variation::key);
        let mut merged: Vec<Variation> = Vec::new();
        for variation in evidence.variations {
            if let Some(last) = merged
                .last_mut()
                .filter(|last| last.same_variant(&variation))
            {
                last.coverage += variation.coverage;
            } else {
                merged.push(variation);
            }
        }
        for variation in &merged {
            eprintln!(
                "{:?} {} {}",
                variation.kind, variation.position, variation.length
            );
        }
        let matrix = read_matrix(&self.matrix, &imperfect)?;
        let mut stats = evaluate_snps(&merged, matrix);
        stats.sort_by_key(|counts| Reverse(counts.matches));
        let curated = select_lineages(stats);
        for counts in &curated {
            eprintln!("Top match: {counts}");
        }
        let coverages = assign_relative_coverages(
            &curated,
            &evidence.alpha_coverages,
            &evidence.meaningful_coverages,
        );
        let mut out = BufWriter::new(File::create(
            context.launch.output_dir.join("lineages.csv"),
        )?);
        writeln!(out, "Lineage,Abundance")?;
        for (lineage, coverage) in coverages {
            writeln!(
                out,
                "{lineage},{}",
                crate::common::io::graph::cigar::format_default_float(coverage)
            )?;
        }
        out.flush()
    }
}

impl AssemblyStage<AssemblyContext> for WastewaterDisentangle {
    fn name(&self) -> &str {
        "Wastewater Disentangle"
    }

    fn id(&self) -> &str {
        "wastewater_disentangle"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        self.execute(context)
    }
}
