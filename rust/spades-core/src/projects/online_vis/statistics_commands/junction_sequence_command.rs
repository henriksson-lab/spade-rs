// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::alignment::sequence_mapper::{MappingPathFixer, check_contiguous};
use crate::common::assembly_graph::{
    core::graph::EdgeId,
    paths::{mapping_path::Path, path_utils::path_sequence},
};

use super::super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_edge_exists, fire_bad_argument},
};

pub const JUNCTION_SEQUENCE: Command = Command::local(
    "junction_sequence",
    "junction_sequence <insert_size> <edge_id> <edge_id> [...]\nPrint the sequence of the repaired path and flanks.",
    3,
    junction_sequence,
);

fn junction_sequence(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Ok(insert_size) = args[1].parse::<usize>() else {
        return fire_bad_argument(out, &args[1]);
    };
    let graph = env.graph();
    let mut edges = Vec::new();
    for value in &args[2..] {
        let Ok(id) = value.parse() else {
            return fire_bad_argument(out, value);
        };
        let edge = EdgeId::new(id);
        if !check_edge_exists(out, graph, edge)? {
            return Ok(());
        }
        edges.push(edge);
    }
    writeln!(out, "Insert size {insert_size}")?;
    write!(out, "Provided path: ")?;
    for &edge in &edges {
        write!(out, "{} ; ", graph.edge_str(edge))?;
    }
    writeln!(out)?;
    let end = graph.edge_length(*edges.last().expect("at least two edges"));
    let path = MappingPathFixer::new(graph).try_fix_path(&Path::new(edges, 0, end), insert_size);
    let edges = path.sequence();
    if !check_contiguous(graph, edges) || edges.len() < 2 {
        return writeln!(out, "Couldn't fix path!");
    }
    writeln!(out, "Successfully fixed path")?;
    let intermediate: usize = edges[1..edges.len() - 1]
        .iter()
        .map(|&edge| graph.edge_length(edge))
        .sum();
    let Some(flank) = insert_size.checked_sub(graph.k() as usize + intermediate) else {
        return writeln!(out, "Intermediate sequence too long");
    };
    writeln!(out, "Flank length {flank}")?;
    let first_length = graph.edge_length(edges[0]);
    let last_length = graph.edge_length(edges[edges.len() - 1]);
    if first_length < flank || last_length < flank {
        return writeln!(
            out,
            "Flanking path edges can not be shorter than flank length!"
        );
    }
    let path = Path::new(edges.to_vec(), first_length - flank, flank);
    writeln!(out, "Outputting sequence:\n{}", path_sequence(graph, &path))
}
