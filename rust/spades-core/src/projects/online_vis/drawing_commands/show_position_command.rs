// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
};
use super::{draw_position_command::vertex_at_position, drawing_command::show_picture};

pub const SHOW_POSITION: Command = Command::local(
    "show_position",
    "show_position <position> [--rc]\nWrite the graph neighborhood of a reference k-mer to a DOT file.",
    1,
    show_position,
);

fn show_position(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    if let Some(vertex) = vertex_at_position(env, args, out)? {
        show_picture(env, vertex, &args.get_all_arguments()[1], out)?;
    }
    Ok(())
}
