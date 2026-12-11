// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::core::graph::VertexId;
use crate::common::sequence::rtseq::RtSeq;

use super::super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_position_bounds, fire_bad_argument, fire_no_corresponding_graph_location},
};
use super::drawing_command::draw_picture;

pub const DRAW_POSITION: Command = Command::local(
    "draw_position",
    "draw_position <position> [--rc]\nDraw the graph neighborhood of a reference k-mer.",
    1,
    draw_position,
);

pub fn vertex_at_position(
    env: &DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<Option<VertexId>> {
    let value = &arguments.get_all_arguments()[1];
    let Ok(position) = value.parse::<usize>() else {
        fire_bad_argument(out, value)?;
        return Ok(None);
    };
    let mut genome = env.genome();
    if arguments.option("rc") == "true" {
        writeln!(out, "Inverting genome...")?;
        genome = genome.reverse_complement();
    }
    let k = env.k_value() as usize;
    if !check_position_bounds(out, position, genome.size(), k)? {
        return Ok(None);
    }
    let kmer: RtSeq = genome.subseq_from(position).start_runtime(k + 1);
    let kmer = env.kmer_mapper().substitute(&kmer);
    let graph = env.graph();
    let (edge, offset) = env.index().get(graph, &kmer);
    if !edge.is_valid() {
        fire_no_corresponding_graph_location(out, value)?;
        return Ok(None);
    }
    let vertex = if offset.saturating_mul(2) < graph.edge_length(edge) {
        graph.edge_start(edge)
    } else {
        graph.edge_end(edge)
    };
    Ok(Some(vertex))
}

fn draw_position(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    if let Some(vertex) = vertex_at_position(env, arguments, out)? {
        draw_picture(env, vertex, &arguments.get_all_arguments()[1], out)?;
    }
    Ok(())
}
