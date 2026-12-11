// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::io::{
    append_suffix,
    binary::{io_base::IoBase, paired_index::PairedIndicesIo},
    reads::{file_read_flags::FileReadFlags, io_helper::easy_stream, osequencestream::FastaWriter},
};
use crate::common::sequence::rtseq::RtSeq;

use super::{
    annotation::{AnnotationFiller, AnnotationOutStream, AnnotationStream, EdgeAnnotation},
    formats::BinId,
    invalid_option, load_mapping_graph_pack, option_list, option_number, option_path,
    propagate::{AnnotationPropagator, EDGE_LENGTH_THRESHOLD},
    read_binning::bin_reads,
};

pub const USAGE: &str =
    "Usage: prop_binning -k KMER -s SAVES -c CONTIGS -f SPLITS -a ANNOTATION [options]
Propagate bin annotations through the graph and optionally bin paired reads.
  -t LENGTH                 Minimum seed-edge length (default: 2000)
  -b PATH                   File naming the bins of interest
  -n, --names NAME [...]    Sample names in mate-file order
  -l, --lefts PATH [...]    Left mate files
  -r, --rights PATH [...]   Right mate files
  -o, --out PATH            Root output directory for binned reads
  -p, --dump-annotation PATH  Write propagated annotations
  -e, --dump-edges PATH       Write canonical edge sequences in FASTA";

pub struct Args {
    pub k: u32,
    pub saves_path: PathBuf,
    pub contigs_path: PathBuf,
    pub splits_path: PathBuf,
    pub annotation_path: PathBuf,
    pub length_threshold: usize,
    pub bins_file: Option<PathBuf>,
    pub read_binning: Option<ReadBinningArgs>,
    pub propagation_dump: Option<PathBuf>,
    pub edges_dump: Option<PathBuf>,
}

pub struct ReadBinningArgs {
    pub samples: Vec<PathBuf>,
    pub left_reads: Vec<PathBuf>,
    pub right_reads: Vec<PathBuf>,
    pub output: PathBuf,
}

pub fn process_cmdline(args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut args = args.peekable();
    let (mut k, mut saves, mut contigs, mut splits, mut annotation) =
        (None, None, None, None, None);
    let (mut bins_file, mut output, mut propagation_dump, mut edges_dump) =
        (None, None, None, None);
    let (mut samples, mut left_reads, mut right_reads) = (Vec::new(), Vec::new(), Vec::new());
    let mut length_threshold = EDGE_LENGTH_THRESHOLD;
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = Some(option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE as u32)?),
            Some("-s") => saves = Some(option_path(&mut args, "-s")?),
            Some("-c") => contigs = Some(option_path(&mut args, "-c")?),
            Some("-f") => splits = Some(option_path(&mut args, "-f")?),
            Some("-a") => annotation = Some(option_path(&mut args, "-a")?),
            Some("-t") => length_threshold = option_number(&mut args, "-t", ..)?,
            Some("-b") => bins_file = Some(option_path(&mut args, "-b")?),
            Some("-n" | "--names") => samples.extend(
                option_list(&mut args, "--names")?
                    .into_iter()
                    .map(PathBuf::from),
            ),
            Some("-l" | "--lefts") => left_reads.extend(
                option_list(&mut args, "--lefts")?
                    .into_iter()
                    .map(PathBuf::from),
            ),
            Some("-r" | "--rights") => right_reads.extend(
                option_list(&mut args, "--rights")?
                    .into_iter()
                    .map(PathBuf::from),
            ),
            Some("-o" | "--out") => output = Some(option_path(&mut args, "--out")?),
            Some("-p" | "--dump-annotation") => {
                propagation_dump = Some(option_path(&mut args, "--dump-annotation")?)
            }
            Some("-e" | "--dump-edges") => {
                edges_dump = Some(option_path(&mut args, "--dump-edges")?)
            }
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    let read_binning = match output {
        Some(output)
            if !samples.is_empty()
                && samples.len() == left_reads.len()
                && samples.len() == right_reads.len() =>
        {
            Some(ReadBinningArgs {
                samples,
                left_reads,
                right_reads,
                output,
            })
        }
        None if samples.is_empty() && left_reads.is_empty() && right_reads.is_empty() => None,
        _ => {
            return Err(invalid_option(
                "read binning requires one left and one right file per sample and an output path",
            ));
        }
    };
    Ok(Some(Args {
        k: k.ok_or_else(|| invalid_option("-k is required"))?,
        saves_path: saves.ok_or_else(|| invalid_option("-s is required"))?,
        contigs_path: contigs.ok_or_else(|| invalid_option("-c is required"))?,
        splits_path: splits.ok_or_else(|| invalid_option("-f is required"))?,
        annotation_path: annotation.ok_or_else(|| invalid_option("-a is required"))?,
        length_threshold,
        bins_file,
        read_binning,
        propagation_dump,
        edges_dump,
    }))
}

fn read_bin_names(filename: &Path) -> io::Result<Vec<BinId>> {
    let mut result = Vec::new();
    for line in BufReader::new(File::open(filename)?).lines() {
        if let Some(bin) = line?.split_whitespace().next() {
            result.push(bin.to_owned());
        }
    }
    Ok(result)
}

pub fn dump_edges(graph: &Graph, path: &Path) -> io::Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for edge in graph.canonical_edges() {
        let name = format!("NODE_{}", edge.int_id());
        FastaWriter::write_named(
            &mut output,
            name.as_bytes(),
            graph.edge_nucls(edge).str().as_bytes(),
        )?;
    }
    output.flush()
}

pub fn dump_annotation(graph: &Graph, annotation: &EdgeAnnotation, path: &Path) -> io::Result<()> {
    let mut output = AnnotationOutStream::new(path)?;
    for edge in graph.canonical_edges() {
        let bins: Vec<_> = annotation.annotation(edge).cloned().collect();
        if !bins.is_empty() {
            output.write(&(format!("NODE_{}", edge.int_id()), bins))?;
        }
    }
    output.close()
}

pub fn run(args: Args) -> io::Result<()> {
    let bins = match &args.bins_file {
        Some(path) => read_bin_names(path)?,
        None => Vec::new(),
    };
    let mut pack = load_mapping_graph_pack(args.k, &args.saves_path, 1)?;
    let mut paired_io = PairedIndicesIo::for_graph(&pack.graph);
    let clustered = append_suffix(&args.saves_path, "_cl");
    let paired_base = if append_suffix(&clustered, "_0.prd").try_exists()? {
        &clustered
    } else {
        &args.saves_path
    };
    paired_io.load(paired_base, &mut pack.clustered_indices)?;

    let mut contigs = easy_stream(&args.contigs_path, false, true, FileReadFlags::default())?;
    let mut splits = easy_stream(&args.splits_path, false, true, FileReadFlags::default())?;
    let mut annotation = AnnotationStream::new(&args.annotation_path)?;
    let mut edge_annotation =
        AnnotationFiller::new(&pack, &bins).fill(&mut contigs, &mut splits, &mut annotation)?;
    AnnotationPropagator::new(&pack, args.length_threshold).run(&mut edge_annotation)?;

    if let Some(path) = &args.edges_dump {
        dump_edges(&pack.graph, path)?;
    }
    if let Some(path) = &args.propagation_dump {
        dump_annotation(&pack.graph, &edge_annotation, path)?;
    }
    if let Some(reads) = args.read_binning {
        for ((sample, left), right) in reads
            .samples
            .iter()
            .zip(&reads.left_reads)
            .zip(&reads.right_reads)
        {
            bin_reads(
                &pack,
                &reads.output,
                sample,
                left,
                right,
                &edge_annotation,
                &bins,
            )?;
        }
    }
    Ok(())
}
