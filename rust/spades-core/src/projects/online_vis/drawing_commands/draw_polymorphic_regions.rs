// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::{
    components::graph_component::GraphComponent,
    core::graph::EdgeId,
    paths::path_processor::{PathStorageCallback, process_paths},
};
use crate::common::sequence::{rtseq::RtSeq, sequence::Sequence};
use crate::common::visualization::visualization_utils::write_component_with_style;

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
};

pub const DRAW_POLYMORPHIC: Command = Command::local(
    "draw_polymorphic",
    "draw_polymorphic\nDraw regions between conserved edges of the loaded genome.",
    0,
    draw_polymorphic,
);

fn construct_component(
    env: &DebruijnEnvironment,
    first: EdgeId,
    second: EdgeId,
    window_size: usize,
) -> GraphComponent<'_> {
    let graph = env.graph();
    let mut callback = PathStorageCallback::new(graph);
    let start = graph.edge_end(first);
    process_paths(
        graph,
        0,
        window_size * 4,
        start,
        graph.edge_start(second),
        &mut callback,
        usize::MAX,
    );
    let vertices = std::iter::once(start).chain(
        callback
            .paths()
            .iter()
            .flatten()
            .map(|&edge| graph.edge_end(edge)),
    );
    GraphComponent::from_vertices(graph, vertices, false, "")
}

fn draw_picture(
    env: &DebruijnEnvironment,
    genome: &Sequence,
    out: &mut dyn Write,
) -> io::Result<()> {
    const WINDOW_SIZE: usize = 500;
    let graph = env.graph();
    let kmer_length = env.k_value() as usize + 1;
    let limit = genome.size().saturating_sub(WINDOW_SIZE + kmer_length);
    let lookup = |offset| {
        let kmer: RtSeq = genome.subseq_from(offset).start_runtime(kmer_length);
        env.index().get(graph, &env.kmer_mapper().substitute(&kmer))
    };
    let mut position = 0;
    while position < limit {
        let (first, first_offset) = lookup(position);
        if !first.is_valid() {
            position += 1;
            continue;
        }
        let first_length = graph.edge_length(first);
        if first_length < 300 {
            position += first_length.saturating_sub(first_offset) + 1;
            continue;
        }
        let (second, second_offset) = lookup(position + WINDOW_SIZE);
        if !second.is_valid() {
            position += 1;
            continue;
        }
        let second_length = graph.edge_length(second);
        if second_length >= 300 && first != second {
            let component = construct_component(env, first, second, WINDOW_SIZE);
            if component.e_size() > 5 {
                let id = component
                    .vertices()
                    .first()
                    .expect("nonempty component")
                    .int_id();
                let filename = env.folder().join(format!("{id}.dot"));
                write_component_with_style(
                    &component,
                    &filename,
                    true,
                    |vertex| match (
                        component.entrances().contains(&vertex),
                        component.exits().contains(&vertex),
                    ) {
                        (true, true) => "green",
                        (true, false) => "orange",
                        (false, true) => "red",
                        (false, false) => "white",
                    },
                    |_| "black".to_owned(),
                    Some(env.labeler()),
                )?;
                writeln!(out, "Component is written to {}", filename.display())?;
            }
        }
        position += second_length.saturating_sub(second_offset) + 1;
    }
    Ok(())
}

fn draw_polymorphic(
    env: &mut DebruijnEnvironment,
    _: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    std::fs::create_dir_all(env.folder())?;
    let genome = env.genome();
    if genome.empty() {
        return writeln!(out, "Reference genome is not uploaded");
    }
    draw_picture(env, &genome, out)?;
    writeln!(out, "End")
}
