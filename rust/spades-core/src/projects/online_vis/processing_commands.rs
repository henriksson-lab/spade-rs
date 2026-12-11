// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::{
    graph_support::basic_edge_conditions::{EdgeCondition, LengthUpperBound},
    index::edge_position_index::PositionGraph,
};
use crate::common::pipeline::graph_pack_helpers::{clear_quality, fill_quality};
use crate::common::stages::simplification_pipeline::{
    graph_simplification::tip_clipper_with_condition, simplification_settings::SimplifInfoContainer,
};

use super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
    errors::fire_bad_argument,
};

pub const CLIP_TIPS: Command = Command::local(
    "clip_tips",
    "clip_tips [<length>] [Y/y]\nClip tips using the requested length or retain genome-mapped edges.",
    0,
    clip_tips,
);

fn clip_tips(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let length = if let Some(value) = args.get(1) {
        match value.parse::<usize>() {
            Ok(length) => length,
            Err(_) => return fire_bad_argument(out, value),
        }
    } else {
        env.edge_length_bound()
    };
    let mut protect_reference = args
        .get(2)
        .is_some_and(|value| value.eq_ignore_ascii_case("y"));
    if protect_reference {
        writeln!(out, "Trying to activate genome quality condition")?;
        if env.genome().empty() {
            writeln!(out, "No reference was provided!!!")?;
            protect_reference = false;
        } else {
            writeln!(out, "Genome quality condition will be used")?;
            clear_quality(env.graph_pack());
            fill_quality(env.graph_pack());
        }
    }
    let pack = env.graph_pack_mut();
    let quality = &pack.edge_quality;
    let condition = |graph: &PositionGraph, edge| {
        if protect_reference {
            quality.is_zero_quality(graph, edge)
        } else {
            LengthUpperBound::new(length).check(graph, edge)
        }
    };
    let mut info = SimplifInfoContainer::default();
    info.set_chunk_cnt(10);
    let mut algorithm = tip_clipper_with_condition(&mut pack.graph, condition, info, None, true);
    algorithm.run(&mut pack.graph, false, 1.0);
    Ok(())
}
