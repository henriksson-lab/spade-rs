// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};
use std::path::Path;

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph},
    handlers::edges_position_handler::EdgePosition,
    paths::mapping_path::{MappingPath, MappingRange},
};
use crate::common::io::{
    append_suffix,
    binary::{io_base::IoBase, paired_index::PairedIndexIo},
    reads::{
        file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
        single_read::SingleRead,
    },
};
use crate::common::paired_info::paired_info::PairedInfoIndex;

use super::super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_file_exists, fire_bad_argument},
};
use super::drawing_command::{
    draw_pictures_along_contig, draw_pictures_along_path, write_path_components,
};

pub const DRAW_UNRESOLVED_ASSEMBLY: Command = Command::local(
    "draw_unresolved_wrt_assembly",
    "draw_unresolved_wrt_assembly <contigs_file> <prefix_of_base_assembly> <unique_edge_length> [<contig_count>]",
    3,
    draw_unresolved_wrt_assembly,
);
pub const DRAW_UNRESOLVED_REFERENCE: Command = Command::local(
    "draw_unresolved_wrt_reference",
    "draw_unresolved_wrt_reference <max_gap_length> <prefix_of_base_assembly> <unique_edge_length> [<gap_count>]",
    3,
    draw_unresolved_wrt_reference,
);
pub const DRAW_POORLY_ASSEMBLED: Command = Command::local(
    "draw_poorly_assembled",
    "draw_poorly_assembled <contigs_file> <prefix_of_base_assembly> [<contig_count>]",
    2,
    draw_poorly_assembled,
);
pub const DRAW_COVERAGE_DROPS: Command = Command::local(
    "draw_coverage_drops",
    "draw_coverage_drops <contigs_file> [<contig_count>]",
    1,
    draw_coverage_drops,
);

pub struct RepeatInfo {
    pub first: EdgeId,
    pub second: EdgeId,
    pub genomic_gap: usize,
    pub reference_path: Vec<EdgeId>,
    pub sequence_name: String,
    pub local_count: usize,
}

pub trait RepeatProcessor {
    fn process_unresolved(
        &self,
        _: &DebruijnEnvironment,
        _: &RepeatInfo,
        _: &mut dyn Write,
    ) -> io::Result<()> {
        Ok(())
    }

    fn process_resolved(
        &self,
        _: &DebruijnEnvironment,
        _: &RepeatInfo,
        _: &mut dyn Write,
    ) -> io::Result<()> {
        Ok(())
    }
}

pub struct StructuredFileLogger;

impl StructuredFileLogger {
    fn log(&self, env: &DebruijnEnvironment, info: &RepeatInfo, resolved: bool) {
        let path_length: usize = info
            .reference_path
            .iter()
            .map(|&edge| env.graph().edge_length(edge))
            .sum();
        eprintln!(
            "RI: {} {} {} {path_length} {} {}",
            u8::from(resolved),
            info.genomic_gap,
            info.reference_path.len(),
            info.first,
            info.second
        );
    }
}

impl RepeatProcessor for StructuredFileLogger {
    fn process_unresolved(
        &self,
        env: &DebruijnEnvironment,
        info: &RepeatInfo,
        _: &mut dyn Write,
    ) -> io::Result<()> {
        self.log(env, info, false);
        Ok(())
    }

    fn process_resolved(
        &self,
        env: &DebruijnEnvironment,
        info: &RepeatInfo,
        _: &mut dyn Write,
    ) -> io::Result<()> {
        self.log(env, info, true);
        Ok(())
    }
}

pub struct ReadableUnresolvedLogger;

impl RepeatProcessor for ReadableUnresolvedLogger {
    fn process_unresolved(
        &self,
        env: &DebruijnEnvironment,
        info: &RepeatInfo,
        out: &mut dyn Write,
    ) -> io::Result<()> {
        writeln!(
            out,
            "Genomic gap: {}, number of edges: {}, edge 1: {}, edge 2 {}",
            info.genomic_gap,
            info.reference_path.len(),
            env.graph().edge_str(info.first),
            env.graph().edge_str(info.second),
        )
    }
}

pub struct UnresolvedPrinter;

impl RepeatProcessor for UnresolvedPrinter {
    fn process_unresolved(
        &self,
        env: &DebruijnEnvironment,
        info: &RepeatInfo,
        out: &mut dyn Write,
    ) -> io::Result<()> {
        let folder = env.folder().join(format!(
            "{}_{}",
            env.get_formatted_picture_counter(),
            info.sequence_name
        ));
        std::fs::create_dir_all(&folder)?;
        let filename = folder.join(format!(
            "{}_{}_{}_{}_",
            info.local_count, info.genomic_gap, info.first, info.second
        ));
        write_path_components(env, &info.reference_path, &filename)?;
        writeln!(out, "The pictures is written to {:?}", filename)
    }
}

struct PairedInfoChecker(PairedInfoIndex);

impl PairedInfoChecker {
    fn new(env: &DebruijnEnvironment) -> io::Result<Self> {
        let mut index = PairedInfoIndex::new();
        let prefix = append_suffix(env.path(), "_cl_0");
        if append_suffix(&prefix, ".prd").try_exists()? {
            PairedIndexIo::for_graph(env.graph()).load(&prefix, &mut index)?;
        }
        Ok(Self(index))
    }
}

impl RepeatProcessor for PairedInfoChecker {
    fn process_unresolved(
        &self,
        _: &DebruijnEnvironment,
        info: &RepeatInfo,
        _: &mut dyn Write,
    ) -> io::Result<()> {
        for edge in std::iter::once(info.first)
            .chain(info.reference_path.iter().copied())
            .chain(std::iter::once(info.second))
        {
            if !self.0.contains_pair(info.first, edge) {
                eprintln!("NO_PI: {} {} {edge}", info.first, info.second);
            }
        }
        Ok(())
    }
}

struct DrawUnresolvedRepeatsCommand<'a> {
    processors: &'a [&'a dyn RepeatProcessor],
}

impl DrawUnresolvedRepeatsCommand<'_> {
    const REF_PREFIX: &'static [u8] = b"ref";
    const GAP_DIFF_THRESHOLD: usize = 1000;
    const GOOD_MAPPING_COEFFICIENT: f64 = 0.7;

    fn gather_positions(
        env: &DebruijnEnvironment,
        edge: EdgeId,
        prefix: &[u8],
    ) -> Vec<EdgePosition> {
        env.labeler()
            .get_edge_positions(edge)
            .into_iter()
            .filter(|pos| pos.contig_id.starts_with(prefix))
            .collect()
    }

    fn reference_position(env: &DebruijnEnvironment, edge: EdgeId) -> Option<EdgePosition> {
        let mut positions = Self::gather_positions(env, edge, Self::REF_PREFIX).into_iter();
        let position = positions.next()?;
        positions.next().is_none().then_some(position)
    }

    fn find_reference_path(
        env: &DebruijnEnvironment,
        first: &EdgePosition,
        second: &EdgePosition,
    ) -> MappingPath<EdgeId> {
        let genome = env.genome();
        let reference = if first.contig_id.as_slice() == b"ref0" {
            genome
        } else {
            genome.reverse_complement()
        };
        let start = first.mr.initial_range.end_pos;
        let end = second
            .mr
            .initial_range
            .start_pos
            .saturating_add(env.k_value() as usize);
        if end < start || end > reference.size() {
            return MappingPath::default();
        }
        env.mapper()
            .map_sequence(&reference.subseq(start, end), false)
    }

    fn genomic_gap(first: &EdgePosition, second: &EdgePosition) -> Option<usize> {
        if first.contig_id != second.contig_id {
            return None;
        }
        second
            .mr
            .initial_range
            .start_pos
            .checked_sub(first.mr.initial_range.end_pos)
    }

    fn gather_names(env: &DebruijnEnvironment, edge: EdgeId, prefix: &[u8]) -> BTreeSet<Vec<u8>> {
        Self::gather_positions(env, edge, prefix)
            .into_iter()
            .map(|pos| pos.contig_id)
            .collect()
    }

    fn belong_to_same_contig(
        env: &DebruijnEnvironment,
        first: EdgeId,
        second: EdgeId,
        prefix: &[u8],
    ) -> bool {
        !Self::gather_names(env, first, prefix)
            .is_disjoint(&Self::gather_names(env, second, prefix))
    }

    fn check_mapping(edge_length: usize, mapped_length: usize) -> bool {
        mapped_length as f64 > Self::GOOD_MAPPING_COEFFICIENT * edge_length as f64
    }

    fn edges_of_interest(
        env: &DebruijnEnvironment,
        mapping: &MappingPath<EdgeId>,
        length: usize,
    ) -> Vec<(EdgeId, MappingRange, EdgePosition)> {
        mapping
            .iter()
            .filter_map(|(edge, range)| {
                let edge_length = env.graph().edge_length(edge);
                if edge_length < length
                    || !Self::check_mapping(edge_length, range.mapped_range.size())
                {
                    return None;
                }
                Self::reference_position(env, edge).map(|pos| (edge, range, pos))
            })
            .collect()
    }

    fn analyze_gaps(
        &self,
        env: &DebruijnEnvironment,
        contig: &SingleRead,
        base_prefix: &[u8],
        edge_length: usize,
        max_genomic_gap: usize,
        max_gaps: usize,
        out: &mut dyn Write,
    ) -> io::Result<bool> {
        let mapping = env.mapper().map_read(contig, false);
        let relevant = Self::edges_of_interest(env, &mapping, edge_length);
        let mut local_count = 0;
        let mut unresolved = false;
        for window in relevant.windows(2) {
            if local_count >= max_gaps {
                writeln!(out, "Number of gaps exceeded {max_gaps}")?;
                break;
            }
            let (first, first_range, first_ref) = &window[0];
            let (second, second_range, second_ref) = &window[1];
            let Some(genomic_gap) = Self::genomic_gap(first_ref, second_ref) else {
                continue;
            };
            let reference = Self::find_reference_path(env, first_ref, second_ref);
            if reference.empty() {
                continue;
            }
            let mut reference_path = env.path_finder().find_read_path(&reference);
            if reference_path.is_empty() {
                reference_path = reference.simple_path().to_vec();
            }
            let contig_gap = second_range.initial_range.start_pos as i128
                - first_range.initial_range.end_pos as i128;
            if contig_gap.abs_diff(genomic_gap as i128) >= Self::GAP_DIFF_THRESHOLD as u128
                || genomic_gap >= max_genomic_gap
            {
                continue;
            }
            let info = RepeatInfo {
                first: *first,
                second: *second,
                genomic_gap,
                reference_path,
                sequence_name: String::from_utf8_lossy(contig.name()).into_owned(),
                local_count,
            };
            local_count += 1;
            let resolved = Self::belong_to_same_contig(env, *first, *second, base_prefix);
            for processor in self.processors {
                if resolved {
                    processor.process_resolved(env, &info, out)?;
                } else {
                    processor.process_unresolved(env, &info, out)?;
                }
            }
            unresolved |= !resolved;
        }
        Ok(unresolved)
    }
}

fn bound(args: &[String], index: usize, out: &mut dyn Write) -> io::Result<Option<usize>> {
    match args.get(index) {
        None => Ok(Some(usize::MAX)),
        Some(value) => match value.parse() {
            Ok(value) => Ok(Some(value)),
            Err(_) => {
                fire_bad_argument(out, value)?;
                Ok(None)
            }
        },
    }
}

fn visit_contigs(
    file: &Path,
    limit: usize,
    env: &mut DebruijnEnvironment,
    out: &mut dyn Write,
    mut visit: impl FnMut(&mut DebruijnEnvironment, &SingleRead, &mut dyn Write) -> io::Result<()>,
) -> io::Result<()> {
    if !check_file_exists(out, file)? {
        return Ok(());
    }
    let mut reader = FileReadStream::new(file, FileReadFlags::default())?;
    let mut contig = SingleRead::default();
    for _ in 0..limit {
        if reader.eof() {
            break;
        }
        reader.read(&mut contig)?;
        writeln!(
            out,
            "Considering contig {}",
            String::from_utf8_lossy(contig.name())
        )?;
        visit(env, &contig, out)?;
    }
    reader.close()
}

fn draw_unresolved_wrt_assembly(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Some(length) = bound(args, 3, out)? else {
        return Ok(());
    };
    let Some(contig_count) = bound(args, 4, out)? else {
        return Ok(());
    };
    let this = DrawUnresolvedRepeatsCommand {
        processors: &[&StructuredFileLogger],
    };
    visit_contigs(
        Path::new(&args[1]),
        contig_count,
        env,
        out,
        |env, contig, out| {
            if this.analyze_gaps(
                env,
                contig,
                args[2].as_bytes(),
                length,
                usize::MAX,
                usize::MAX,
                out,
            )? {
                env.inc_pic_counter();
            }
            Ok(())
        },
    )
}

fn draw_unresolved_wrt_reference(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Some(max_gap) = bound(args, 1, out)? else {
        return Ok(());
    };
    let Some(length) = bound(args, 3, out)? else {
        return Ok(());
    };
    let Some(gap_count) = bound(args, 4, out)? else {
        return Ok(());
    };
    let genome = env.genome();
    if genome.empty() {
        return writeln!(out, "Reference genome hasn't been loaded");
    }
    let read = SingleRead::with_name(b"ref".to_vec(), genome.str().into_bytes(), (0, 0), true)?;
    let paired = PairedInfoChecker::new(env)?;
    let this = DrawUnresolvedRepeatsCommand {
        processors: &[&StructuredFileLogger, &paired],
    };
    this.analyze_gaps(
        env,
        &read,
        args[2].as_bytes(),
        length,
        max_gap,
        gap_count,
        out,
    )?;
    Ok(())
}

fn is_poorly_assembled(
    env: &DebruijnEnvironment,
    contig: &SingleRead,
    prefix: &[u8],
    out: &mut dyn Write,
) -> io::Result<bool> {
    let path = env.mapper().map_read(contig, false);
    let mut coverage = BTreeMap::<Vec<u8>, usize>::new();
    for &edge in path.simple_path() {
        for position in DrawUnresolvedRepeatsCommand::gather_positions(env, edge, prefix) {
            *coverage.entry(position.contig_id).or_default() += position.mr.mapped_range.size();
        }
    }
    for (name, mapped) in coverage {
        if mapped as f64 > contig.size() as f64 * 0.7 {
            writeln!(
                out,
                "Contig {} was well covered by contig {} of base assembly",
                String::from_utf8_lossy(contig.name()),
                String::from_utf8_lossy(&name)
            )?;
            return Ok(false);
        }
    }
    Ok(true)
}

fn draw_poorly_assembled(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Some(contig_count) = bound(args, 3, out)? else {
        return Ok(());
    };
    visit_contigs(
        Path::new(&args[1]),
        contig_count,
        env,
        out,
        |env, contig, out| {
            if is_poorly_assembled(env, contig, args[2].as_bytes(), out)? {
                writeln!(out, "Was poorly assembled, drawing")?;
                draw_pictures_along_contig(env, contig, out)
            } else {
                writeln!(out, "Was well assembled")
            }
        },
    )
}

fn is_repeat(graph: &Graph, edge: EdgeId) -> bool {
    graph.incoming_edge_count(graph.edge_start(edge)) >= 2
        || graph.outgoing_edge_count(graph.edge_end(edge)) >= 2
}

fn split(graph: &Graph, path: &[EdgeId]) -> Vec<Vec<EdgeId>> {
    let mut parts = Vec::new();
    let mut segment = Vec::new();
    for &edge in path {
        if graph.outgoing_edge_count(graph.edge_end(edge)) == 0 {
            segment.push(edge);
            parts.push(std::mem::take(&mut segment));
        } else {
            if graph.incoming_edge_count(graph.edge_start(edge)) == 0 {
                parts.push(std::mem::take(&mut segment));
            }
            segment.push(edge);
        }
    }
    if !segment.is_empty() {
        parts.push(segment);
    }
    parts
}

fn has_coverage_drops(graph: &Graph, path: &[EdgeId]) -> bool {
    let mut minimum = f64::MAX;
    let mut maximum = 0_f64;
    for &edge in path {
        if graph.edge_length(edge) > 2000 && !is_repeat(graph, edge) {
            let coverage = graph.coverage(edge);
            minimum = minimum.min(coverage);
            maximum = maximum.max(coverage);
        }
    }
    maximum > minimum && maximum - minimum > 25.0
}

fn draw_coverage_drops(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Some(contig_count) = bound(args, 2, out)? else {
        return Ok(());
    };
    visit_contigs(
        Path::new(&args[1]),
        contig_count,
        env,
        out,
        |env, contig, out| {
            let path = env.mapper().map_read(contig, false);
            let label = String::from_utf8_lossy(contig.name());
            for subpath in split(env.graph(), path.simple_path()) {
                if has_coverage_drops(env.graph(), &subpath) {
                    writeln!(out, "Has coverage drops, drawing")?;
                    draw_pictures_along_path(env, &subpath, &label, 0, out)?;
                } else {
                    writeln!(out, "OK")?;
                }
            }
            Ok(())
        },
    )
}
