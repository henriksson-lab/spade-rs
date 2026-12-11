// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph, VertexId},
    paths::path_processor::{PathStorageCallback, process_paths},
};

use super::super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_edge_exists, check_vertex_exists, fire_bad_argument},
};

pub const PRINT_PATHS: Command = Command::local(
    "print_paths",
    "print_paths <from> <to> [<max_length>] [--edge]\nPrint bounded paths between vertices or edges.",
    2,
    print_paths,
);

fn path_length(graph: &Graph, path: &[EdgeId]) -> usize {
    path.iter().map(|&edge| graph.edge_length(edge)).sum()
}

fn print_paths(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Ok(first) = args[1].parse::<u64>() else {
        return fire_bad_argument(out, &args[1]);
    };
    let Ok(second) = args[2].parse::<u64>() else {
        return fire_bad_argument(out, &args[2]);
    };
    let max_length = if let Some(value) = args.get(3) {
        match value.parse::<usize>() {
            Ok(length) => length,
            Err(_) => return fire_bad_argument(out, value),
        }
    } else {
        100_000
    };
    let graph = env.graph();
    let (from, to) = if arguments.option("edge") == "true" {
        let first = EdgeId::new(first);
        let second = EdgeId::new(second);
        if !check_edge_exists(out, graph, first)? || !check_edge_exists(out, graph, second)? {
            return Ok(());
        }
        (graph.edge_end(first), graph.edge_start(second))
    } else {
        (VertexId::new(first), VertexId::new(second))
    };
    if !check_vertex_exists(out, graph, from)? || !check_vertex_exists(out, graph, to)? {
        return Ok(());
    }
    let mut callback = PathStorageCallback::new(graph);
    process_paths(graph, 0, max_length, from, to, &mut callback, usize::MAX);
    let paths = callback.paths();
    writeln!(out, "{} path(s) have been found : ", paths.len())?;
    for (index, path) in paths.iter().enumerate() {
        write!(
            out,
            "{}-th path ({}) ::: ",
            index + 1,
            path_length(graph, path)
        )?;
        for &edge in path {
            write!(out, "{edge}({}) ", graph.edge_length(edge))?;
        }
        writeln!(out)?;
    }
    Ok(())
}
