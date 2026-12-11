// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;

use super::super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_position_bounds, fire_bad_argument, fire_generic_error},
};
use super::drawing_command::draw_pictures_along_path;

pub const DRAW_PART_OF_GENOME: Command = Command::local(
    "draw_part_of_genome",
    "draw_part_of_genome <first_pos> <second_pos> [--rc] [-r]\nDraw the mapped reference interval.",
    2,
    draw_part_of_genome,
);

fn draw_part_of_genome(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let Ok(mut first) = args[1].parse::<usize>() else {
        return fire_bad_argument(out, &args[1]);
    };
    let Ok(mut second) = args[2].parse::<usize>() else {
        return fire_bad_argument(out, &args[2]);
    };
    let mut genome = env.genome();
    if arguments.option("rc") == "true" {
        writeln!(out, "Inverting genome...")?;
        genome = genome.reverse_complement();
    }
    let k = env.k_value() as usize;
    if !check_position_bounds(out, first, genome.size(), k)?
        || !check_position_bounds(out, second, genome.size(), k)?
    {
        return Ok(());
    }
    if first > second {
        return fire_generic_error(out, "The first position must not exceed the second");
    }
    if arguments.contains('r') {
        writeln!(out, "Inverting positions...")?;
        let last = genome.size() - k - 1;
        (first, second) = (last - second, last - first);
    }
    let part = genome.subseq(first, second);
    let mapping = env.mapper().map_sequence(&part, false);
    draw_pictures_along_path(
        env,
        mapping.simple_path(),
        &format!("{}_{}", args[1], args[2]),
        0,
        out,
    )
}
