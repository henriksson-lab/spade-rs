// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
};

pub const CLEAR_POSITION: Command = Command::local(
    "clear_pos",
    "clear_pos\nReset labels to reference positions.",
    0,
    clear_position,
);

fn clear_position(
    env: &mut DebruijnEnvironment,
    _: &ArgumentList,
    _: &mut dyn Write,
) -> io::Result<()> {
    env.reset_positions()
}
