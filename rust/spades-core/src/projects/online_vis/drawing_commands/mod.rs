pub mod draw_connected_command;
pub mod draw_contig_command;
pub mod draw_missasemblies;
pub mod draw_part_of_genome_command;
pub mod draw_polymorphic_regions;
pub mod draw_poorly_assembled;
pub mod draw_position_command;
pub mod drawing_command;
pub mod show_position_command;

use std::io::{self, Write};

use crate::common::assembly_graph::core::graph::{EdgeId, VertexId};

use super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_edge_exists, check_vertex_exists, fire_bad_argument},
};

pub const COMMANDS: &[Command] = &[
    Command::local(
        "draw_vertex",
        "draw_vertex <vertex_id>\nDraw the graph neighborhood of a vertex.",
        1,
        draw_vertex,
    ),
    Command::local(
        "draw_edge",
        "draw_edge <edge_id>\nDraw the graph neighborhood of an edge.",
        1,
        draw_edge,
    ),
    draw_connected_command::DRAW_CONNECTED,
    draw_contig_command::DRAW_CONTIG,
    draw_contig_command::DRAW_CONTIGS,
    draw_missasemblies::DRAW_MISASSEMBLIES,
    draw_part_of_genome_command::DRAW_PART_OF_GENOME,
    draw_polymorphic_regions::DRAW_POLYMORPHIC,
    draw_poorly_assembled::DRAW_UNRESOLVED_ASSEMBLY,
    draw_poorly_assembled::DRAW_UNRESOLVED_REFERENCE,
    draw_poorly_assembled::DRAW_POORLY_ASSEMBLED,
    draw_poorly_assembled::DRAW_COVERAGE_DROPS,
    draw_position_command::DRAW_POSITION,
    show_position_command::SHOW_POSITION,
];

fn draw_vertex(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let value = &args.get_all_arguments()[1];
    let Ok(id) = value.parse() else {
        return fire_bad_argument(out, value);
    };
    let vertex = VertexId::new(id);
    if check_vertex_exists(out, env.graph(), vertex)? {
        drawing_command::draw_vertex(env, vertex, value, out)?;
    }
    Ok(())
}

fn draw_edge(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let value = &args.get_all_arguments()[1];
    let Ok(id) = value.parse() else {
        return fire_bad_argument(out, value);
    };
    let edge = EdgeId::new(id);
    if check_edge_exists(out, env.graph(), edge)? {
        let start = env.graph().edge_start(edge);
        drawing_command::draw_picture(env, start, value, out)?;
    }
    Ok(())
}
