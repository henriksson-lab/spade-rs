// All Rights Reserved. See upstream LICENSE for details.

use super::{
    command::Command, drawing_commands, position_commands, processing_commands, setting_commands,
    statistics_commands,
};

pub fn commands() -> Vec<Command> {
    setting_commands::COMMANDS
        .iter()
        .copied()
        .chain([
            position_commands::FILL_POSITION,
            position_commands::CLEAR_POSITION,
        ])
        .chain(statistics_commands::COMMANDS.iter().copied())
        .chain(drawing_commands::COMMANDS.iter().copied())
        .chain([processing_commands::CLIP_TIPS])
        .collect()
}
