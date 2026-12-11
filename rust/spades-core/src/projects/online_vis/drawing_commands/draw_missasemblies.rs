// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};
use std::path::Path;

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::{core::graph::EdgeId, paths::mapping_path::MappingPath};
use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
    single_read::SingleRead,
};
use crate::common::visualization::position_filler::fill_pos_from_file;

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
    errors::check_file_exists,
};
use super::drawing_command::draw_pictures_along_path;

pub const DRAW_MISASSEMBLIES: Command = Command::local(
    "draw_misassemblies",
    "draw_misassemblies <misassembled_contigs_file>\nDraw likely misassembly locations relative to the loaded reference.",
    1,
    draw_misassemblies,
);

fn filter_non_unique(edges: &[EdgeId], genome_edges: &[EdgeId]) -> Vec<(usize, EdgeId)> {
    let duplicates = |path: &[EdgeId]| {
        let mut seen = BTreeSet::new();
        path.iter()
            .copied()
            .filter(|&edge| !seen.insert(edge))
            .collect::<BTreeSet<_>>()
    };
    let duplicate_edges = duplicates(edges);
    let duplicate_genome_edges = duplicates(genome_edges);
    edges
        .iter()
        .copied()
        .enumerate()
        .filter(|(_, edge)| {
            !duplicate_edges.contains(edge) && !duplicate_genome_edges.contains(edge)
        })
        .collect()
}

fn process_contig(
    env: &mut DebruijnEnvironment,
    genome_edges: &[EdgeId],
    anchors: &BTreeMap<EdgeId, (bool, usize)>,
    path: &MappingPath<EdgeId>,
    name: &str,
    out: &mut dyn Write,
) -> io::Result<()> {
    const ALLOWED_ERROR: u128 = 3000;
    let edges = path.simple_path();
    let filtered_edges = filter_non_unique(edges, genome_edges);
    if filtered_edges.len() < 2 {
        return Ok(());
    }

    let mut baseline: Option<(bool, i128)> = None;
    let mut index = 0;
    while let Some(&(position, edge)) = filtered_edges.get(index) {
        let label = format!("{name}_{edge}");
        if let Some(&(reverse, start)) = anchors.get(&edge) {
            let difference =
                start as i128 - path.mapping_at(position).initial_range.start_pos as i128;
            if let Some((old_reverse, old_difference)) = baseline {
                if reverse != old_reverse || difference.abs_diff(old_difference) > ALLOWED_ERROR {
                    draw_pictures_along_path(env, &[edge], &label, 0, out)?;
                    baseline = Some((reverse, difference));
                }
            } else {
                baseline = Some((reverse, difference));
            }
            index += 1;
            continue;
        }

        while let Some(&(_, edge)) = filtered_edges.get(index) {
            if anchors.contains_key(&edge) {
                break;
            }
            index += 1;
        }
        let end = filtered_edges
            .get(index)
            .map_or(edges.len(), |&(position, _)| position + 1);
        draw_pictures_along_path(env, &edges[position..end], &label, 0, out)?;
        baseline = None;
    }
    Ok(())
}

fn draw_misassemblies(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let file = Path::new(&arguments.get_all_arguments()[1]);
    if !check_file_exists(out, file)? {
        return Ok(());
    }
    let genome = env.genome();
    if genome.empty() {
        return writeln!(
            out,
            "Reference should be loaded. Command will not be executed"
        );
    }

    fill_pos_from_file(env.graph_pack(), file, b"miss", true)?;
    writeln!(out, "All contigs are mapped")?;
    let forward = env.mapper().map_sequence(&genome, false);
    let reverse = env
        .mapper()
        .map_sequence(&genome.reverse_complement(), false);
    let mut genome_edges = env.path_finder().find_read_path(&forward);
    genome_edges.extend(env.path_finder().find_read_path(&reverse));
    let mut anchors = BTreeMap::new();
    for (reverse, path) in [(false, &forward), (true, &reverse)] {
        for (edge, range) in path.iter() {
            anchors.insert(edge, (reverse, range.initial_range.start_pos));
        }
    }
    writeln!(out, "Genome is mapped")?;

    let mut reader = FileReadStream::new(file, FileReadFlags::default())?;
    let mut read = SingleRead::default();
    while !reader.eof() {
        reader.read(&mut read)?;
        let path = env.mapper().map_read(&read, false);
        let name = String::from_utf8_lossy(read.name());
        process_contig(env, &genome_edges, &anchors, &path, &name, out)?;
        writeln!(out, "Read {name} is processed.")?;
    }
    reader.close()
}
