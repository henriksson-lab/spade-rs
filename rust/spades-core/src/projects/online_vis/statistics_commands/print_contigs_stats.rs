// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};
use std::path::Path;

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    paths::{
        mapping_path::Path as EdgePath,
        path_processor::{PathStorageCallback, process_paths},
    },
};
use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
    single_read::SingleRead,
};
use crate::common::sequence::sequence::Sequence;

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
    errors::check_file_exists,
};

pub const PRINT_CONTIGS_STATS: Command = Command::local(
    "print_contigs_stats",
    "print_contigs_stats <contigs_file> [--stats]\nReport whether contigs align contiguously to the reference graph path.",
    1,
    print_contigs_stats,
);

fn try_close_gap(graph: &Graph, from: VertexId, to: VertexId) -> Vec<EdgeId> {
    if from == to {
        return Vec::new();
    }
    let mut callback = PathStorageCallback::new(graph);
    process_paths(graph, 0, 50, from, to, &mut callback, usize::MAX);
    callback.paths().first().cloned().unwrap_or_default()
}

fn try_fix_path(graph: &Graph, path: &EdgePath<EdgeId>) -> Vec<EdgeId> {
    let Some(&first) = path.sequence().first() else {
        return Vec::new();
    };
    let mut result = vec![first];
    for edges in path.sequence().windows(2) {
        result.extend(try_close_gap(
            graph,
            graph.edge_end(edges[0]),
            graph.edge_start(edges[1]),
        ));
        result.push(edges[1]);
    }
    result
}

fn process_contig(
    mapper: &dyn SequenceMapper,
    contig: &Sequence,
    genome_path: &[EdgeId],
    name: &str,
    extended: bool,
    out: &mut dyn Write,
) -> io::Result<bool> {
    if extended {
        writeln!(
            out,
            " Checking the contig {name}\n Length {}",
            contig.size()
        )?;
    }
    let path = mapper.map_sequence(contig, false);
    let edges = path.simple_path();
    let Some(&first) = edges.first() else {
        if extended {
            writeln!(out, "Contig could not be aligned at all!")?;
        }
        return Ok(false);
    };
    let mut found = false;
    for (i, &edge) in genome_path.iter().enumerate() {
        if edge == first {
            found = true;
            for (shift, &query_edge) in edges.iter().enumerate().skip(1) {
                if genome_path.get(i + shift) != Some(&query_edge) {
                    if extended {
                        writeln!(out, " Break in the edge {query_edge}")?;
                    }
                    return Ok(false);
                }
            }
        }
    }
    if extended {
        if found {
            writeln!(out, " No misassemblies")?;
        } else {
            writeln!(out, " First edge {first} was not found")?;
        }
    }
    Ok(found)
}

fn print_contigs_stats(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let path = Path::new(&arguments.get_all_arguments()[1]);
    if !check_file_exists(out, path)? {
        return Ok(());
    }
    let extended = arguments.option("stats") == "true";
    let mut reader = FileReadStream::new(path, FileReadFlags::default())?;
    let mapper = env.mapper();
    let genome_path = mapper.map_sequence(&env.genome(), false);
    let genome_path = try_fix_path(env.graph(), &genome_path.path());
    let mut read = SingleRead::default();
    while !reader.eof() {
        reader.read(&mut read)?;
        if read.is_valid() {
            let name = String::from_utf8_lossy(read.name());
            let contig = read.sequence(false);
            let direct = process_contig(
                &mapper,
                &contig,
                &genome_path,
                &format!("CONTIG_{name}"),
                extended,
                out,
            )?;
            let reverse = process_contig(
                &mapper,
                &contig.reverse_complement(),
                &genome_path,
                &format!("CONTIG_{name}_RC"),
                extended,
                out,
            )?;
            let result = if direct || reverse {
                "OKAY"
            } else {
                "MISASSEMBLED"
            };
            writeln!(out, " contig {name} is {result}")?;
        }
    }
    reader.close()
}
