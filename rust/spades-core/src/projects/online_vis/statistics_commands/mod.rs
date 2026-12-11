pub mod junction_sequence_command;
pub mod print_contigs_stats;
pub mod print_edge_command;
pub mod print_paths_command;

use super::command::Command;

pub const COMMANDS: &[Command] = &[
    junction_sequence_command::JUNCTION_SEQUENCE,
    print_contigs_stats::PRINT_CONTIGS_STATS,
    print_edge_command::PRINT_EDGE,
    print_paths_command::PRINT_PATHS,
];
