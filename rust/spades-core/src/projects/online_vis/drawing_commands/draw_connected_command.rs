// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
    errors::fire_bad_argument,
};
use super::drawing_command::draw_connected_components;

pub const DRAW_CONNECTED: Command = Command::local(
    "draw_connected",
    "draw_connected [<min_size> [<max_size>]]\nDraw connected graph components in the specified size range.",
    0,
    draw_connected,
);

fn draw_connected(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let mut limits = [1, 1_000_000_000];
    for (limit, value) in limits.iter_mut().zip(args.iter().skip(1)) {
        match value.parse::<usize>() {
            Ok(value) => *limit = value,
            Err(_) => return fire_bad_argument(out, value),
        }
    }
    draw_connected_components(env, limits[0], limits[1], "", out)
}
