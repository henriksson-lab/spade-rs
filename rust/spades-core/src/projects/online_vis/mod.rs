pub mod argument_list;
pub mod base_commands;
pub mod command;
pub mod command_mapping;
pub mod debruijn_commands;
pub mod debruijn_environment;
pub mod debruijn_online_visualizer;
pub mod drawing_commands;
pub mod environment;
pub mod errors;
pub mod history;
pub mod loaded_environments;
pub mod online_visualizer;
pub mod position_commands;
pub mod processing_commands;
pub mod setting_commands;
#[cfg(all(target_os = "linux", target_has_atomic = "64"))]
mod standard_vis;
pub mod statistics_commands;
pub mod vis_utils;

use std::io::{self, BufRead, Write};
use std::path::Path;

use crate::common::utils::memory_limit::limit_memory;

use self::online_visualizer::VisConfig;

pub fn run(
    config: &Path,
    input: &mut dyn BufRead,
    output: &mut dyn Write,
    interactive: bool,
) -> io::Result<()> {
    let config = VisConfig::from_path(config)?;
    writeln!(output, "\nGAF (Graph Analysis Framework) started")?;
    writeln!(output, "Print help to see readme file")?;
    if let Some(limit) = config.max_memory {
        limit_memory(limit)?;
    }
    let mut visualizer = debruijn_online_visualizer::init(config)?;
    visualizer.run(input, output, interactive, None)
}
