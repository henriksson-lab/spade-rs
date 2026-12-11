// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::io::reads::{
    file_read_flags::FileReadFlags,
    io_helper::{SingleStream, easy_stream},
    single_read::SingleRead,
};
use crate::common::pipeline::{
    graph_pack::GraphPack, graph_pack_helpers::ensure_pos, sequence_mapper_gp_api::mapper_instance,
};
use crate::common::sequence::rtseq::RtSeq;
use crate::common::visualization::position_filler::fill_pos_from_file;

use super::annotation::{AnnotationFiller, AnnotationStream, EdgeAnnotation};
use super::formats::BinId;
use super::{invalid_option, load_mapping_graph_pack, option_list, option_number, option_path};

pub const USAGE: &str = "Usage: stats -k KMER -s SAVES -r GENOME [GENOME ...] -f SPLITS -c CONTIGS -a ANNOTATION -e EDGES -p PROPAGATED -o TABLE [-b BIN [BIN ...]]";

pub struct Args {
    pub k: u32,
    pub saves_path: PathBuf,
    pub genome_paths: Vec<PathBuf>,
    pub contigs_path: PathBuf,
    pub splits_path: PathBuf,
    pub edges_path: PathBuf,
    pub annotation: PathBuf,
    pub propagated_annotation: PathBuf,
    pub table: PathBuf,
    pub bins_of_interest: Vec<BinId>,
}

pub fn process_cmdline(args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut args = args.peekable();
    let (mut k, mut saves, mut genomes, mut contigs, mut splits, mut edges) =
        (None, None, Vec::new(), None, None, None);
    let (mut annotation, mut propagated, mut table) = (None, None, None);
    let mut bins_of_interest = Vec::new();
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = Some(option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE as u32)?),
            Some("-s") => saves = Some(option_path(&mut args, "-s")?),
            Some("-r") => {
                genomes.extend(option_list(&mut args, "-r")?.into_iter().map(PathBuf::from))
            }
            Some("-c") => contigs = Some(option_path(&mut args, "-c")?),
            Some("-f") => splits = Some(option_path(&mut args, "-f")?),
            Some("-e") => edges = Some(option_path(&mut args, "-e")?),
            Some("-a") => annotation = Some(option_path(&mut args, "-a")?),
            Some("-p") => propagated = Some(option_path(&mut args, "-p")?),
            Some("-o") => table = Some(option_path(&mut args, "-o")?),
            Some("-b") => {
                for bin in option_list(&mut args, "-b")? {
                    bins_of_interest.push(
                        bin.into_string()
                            .map_err(|_| invalid_option("bin names must be valid UTF-8"))?,
                    );
                }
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
    if genomes.is_empty() {
        return Err(invalid_option("-r is required"));
    }
    Ok(Some(Args {
        k: k.ok_or_else(|| invalid_option("-k is required"))?,
        saves_path: saves.ok_or_else(|| invalid_option("-s is required"))?,
        genome_paths: genomes,
        contigs_path: contigs.ok_or_else(|| invalid_option("-c is required"))?,
        splits_path: splits.ok_or_else(|| invalid_option("-f is required"))?,
        edges_path: edges.ok_or_else(|| invalid_option("-e is required"))?,
        annotation: annotation.ok_or_else(|| invalid_option("-a is required"))?,
        propagated_annotation: propagated.ok_or_else(|| invalid_option("-p is required"))?,
        table: table.ok_or_else(|| invalid_option("-o is required"))?,
        bins_of_interest,
    }))
}

fn read_sequence(stream: &mut SingleStream) -> io::Result<SingleRead> {
    if stream.eof() {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "empty reference genome stream",
        ));
    }
    let mut read = SingleRead::default();
    stream.read(&mut read)?;
    Ok(read)
}

fn read_genome(path: &Path) -> io::Result<SingleRead> {
    let mut stream = easy_stream(path, false, true, FileReadFlags::default())?;
    let genome = read_sequence(&mut stream)?;
    stream.close()?;
    Ok(genome)
}

fn load_annotation(
    pack: &GraphPack,
    bins: &[BinId],
    contigs_path: &Path,
    splits_path: &Path,
    annotations: &Path,
) -> io::Result<EdgeAnnotation> {
    let mut contigs = easy_stream(contigs_path, false, true, FileReadFlags::default())?;
    let mut splits = easy_stream(splits_path, false, true, FileReadFlags::default())?;
    let mut annotation = AnnotationStream::new(annotations)?;
    AnnotationFiller::new(pack, bins).fill(&mut contigs, &mut splits, &mut annotation)
}

#[derive(Default)]
struct BinnedInfo {
    count: usize,
    length: usize,
}

impl BinnedInfo {
    fn add_edge_info(&mut self, length: usize) {
        self.count += 1;
        self.length += length;
    }
}

impl fmt::Display for BinnedInfo {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{}\t{}", self.count, self.length)
    }
}

pub fn run(args: Args) -> io::Result<()> {
    let mut pack = load_mapping_graph_pack(args.k, &args.saves_path, 0)?;
    pack.set_attached(pack.edge_positions_handler(), true);
    let mut output = BufWriter::new(File::create(&args.table)?);
    writeln!(
        output,
        "Reference\tAligned edges\tAlignment length\tBinned edges\tBinned length\tUnbinned edges\tUnbinned length\tPre-binned edges\tPre-binned length\tPropagated edges\tPropagated length",
    )?;
    for path in &args.genome_paths {
        let genome = read_genome(path)?;
        fill_pos_from_file(&pack, path, b"", true)?;
        let initial = load_annotation(
            &pack,
            &args.bins_of_interest,
            &args.contigs_path,
            &args.splits_path,
            &args.annotation,
        )?;
        let propagated = load_annotation(
            &pack,
            &args.bins_of_interest,
            &args.edges_path,
            &args.edges_path,
            &args.propagated_annotation,
        )?;
        let mapping = mapper_instance(&pack).map_read(&genome, false);
        ensure_pos(&mut pack)?;
        let mut total = BinnedInfo::default();
        let mut binned = BinnedInfo::default();
        let mut unbinned = BinnedInfo::default();
        let mut pre_binned = BinnedInfo::default();
        let mut propagated_info = BinnedInfo::default();
        let mut unbinned_edges = BTreeSet::new();
        for (edge, range) in &mapping {
            let length = pack.graph.edge_length(edge);
            total.add_edge_info(length);
            let has_initial = initial.annotation(edge).next().is_some();
            let has_propagated = propagated.annotation(edge).next().is_some();
            match (has_initial, has_propagated) {
                (false, false) if unbinned_edges.insert(edge) => {
                    unbinned.add_edge_info(range.mapped_range.size())
                }
                (false, false) => {}
                (false, true) => {
                    propagated_info.add_edge_info(length);
                    binned.add_edge_info(length);
                }
                (true, false) => {
                    pre_binned.add_edge_info(length);
                    eprintln!("Edge {edge} was lost during propagation");
                }
                (true, true) => {
                    pre_binned.add_edge_info(length);
                    binned.add_edge_info(length);
                }
            }
        }
        let reference = path.file_stem().unwrap_or_default().to_string_lossy();
        let reference = reference.replace('\\', "\\\\").replace('"', "\\\"");
        writeln!(
            output,
            "\"{reference}\"\t{total}\t{binned}\t{unbinned}\t{pre_binned}\t{propagated_info}",
        )?;
    }
    output.flush()
}
