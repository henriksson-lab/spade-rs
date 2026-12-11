// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};

use crate::common::assembly_graph::core::graph::EdgeId;

use super::super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_edge_exists, fire_bad_argument},
};

pub const PRINT_EDGE: Command = Command::local(
    "print_edge",
    "print_edge <edge_id>\nPrint graph edge information and sequence.",
    1,
    print_edge,
);

fn print_edge(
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
        writeln!(
            out,
            "{}\n{}",
            env.graph().edge_str(edge),
            env.graph().edge_nucls(edge)
        )?;
    }
    Ok(())
}
