// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};
use std::path::Path;

use crate::common::visualization::position_filler::fill_pos_from_file;

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
    errors::check_file_exists,
};

pub const FILL_POSITION: Command = Command::local(
    "fill_pos",
    "fill_pos <label> <path_to_contigs>\nMap contigs and label their graph positions.",
    2,
    fill_position,
);

fn fill_position(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let file = Path::new(&args[2]);
    if check_file_exists(out, file)? {
        fill_pos_from_file(env.graph_pack(), file, args[1].as_bytes(), true)?;
    }
    Ok(())
}
