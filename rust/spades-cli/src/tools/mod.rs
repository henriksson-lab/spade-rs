use std::{ffi::OsStr, ffi::OsString, process::ExitCode};

use clap::Command;
use spades_core::projects::{mts::run_cli_from as run_mts, spades_tools::run_cli_from as run_cli};

pub(super) type ToolArgs = std::vec::IntoIter<OsString>;

pub(super) fn is_help(args: &ToolArgs) -> bool {
    matches!(args.as_slice(), [flag] if flag == "--help" || flag == "-h")
}

struct Tool {
    name: &'static str,
    previous_name: &'static str,
    dispatch: fn(ToolArgs) -> ExitCode,
}

macro_rules! tools {
    ($( $(#[$attr:meta])* $module:ident: $name:literal, $previous:literal; )*) => {
        $( $(#[$attr])* mod $module; )*
        const TOOLS: &[Tool] = &[
            $( $(#[$attr])* Tool { name: $name, previous_name: $previous, dispatch: $module::dispatch }, )*
        ];
    };
}

tools! {
    binspreader: "binspreader", "binspreader";
    bwa: "bwa", "spades-bwa";
    #[cfg(feature = "modern-aligners")]
    bwa_mem2: "bwa-mem2", "bwa-mem2";
    cds_mapping_stats: "cds-mapping-stats", "cds-mapping-stats";
    cds_subgraphs: "cds-subgraphs", "cds-subgraphs";
    contig_abundance_counter: "contig-abundance-counter", "contig_abundance_counter";
    convert_bin_to_fasta: "convert-bin-to-fasta", "spades-convert-bin-to-fasta";
    core: "core", "spades-core";
    corrector_core: "corrector-core", "spades-corrector-core";
    form_truealignments: "form-truealignments", "form_truealignments";
    gbuilder: "gbuilder", "spades-gbuilder";
    gfa_split: "gfa-split", "spades-gfa-split";
    gmapper: "gmapper", "spades-gmapper";
    graph_exact_finder: "graph-exact-finder", "graph_exact_finder";
    gsimplifier: "gsimplifier", "spades-gsimplifier";
    hammer: "hammer", "spades-hammer";
    #[cfg(feature = "mpi")]
    hpc: "hpc", "spades-hpc";
    ionhammer: "ionhammer", "spades-ionhammer";
    kmer_estimating: "kmer-estimating", "spades-kmer-estimating";
    kmer_multiplicity_counter: "kmer-multiplicity-counter", "kmer_multiplicity_counter";
    kmercount: "kmercount", "spades-kmercount";
    mag_improve: "mag-improve", "mag-improve";
    #[cfg(feature = "modern-aligners")]
    minibwa: "minibwa", "minibwa";
    online_vis: "online-vis", "online_vis";
    open_event_graph: "open-event-graph", "open_event_graph";
    pathracer: "pathracer", "pathracer";
    pathracer_align_kmers_test: "pathracer-align-kmers-test", "pathracer_align_kmers_test";
    pathracer_seq_fs: "pathracer-seq-fs", "pathracer-seq-fs";
    prop_binning: "prop-binning", "prop_binning";
    read_filter: "read-filter", "spades-read-filter";
    spaligner: "spaligner", "spaligner";
    splitter: "splitter", "splitter";
    stats: "stats", "stats";
    unitig_coverage: "unitig-coverage", "unitig-coverage";
}

#[cfg(feature = "modern-aligners")]
fn utf8_args(program: &str, args: ToolArgs) -> Option<Vec<String>> {
    std::iter::once(Some(program.to_owned()))
        .chain(args.map(|arg| arg.into_string().ok()))
        .collect::<Option<Vec<_>>>()
        .or_else(|| {
            eprintln!("{program} arguments must be UTF-8");
            None
        })
}

pub(crate) fn add_subcommands(command: Command) -> Command {
    command.subcommands(TOOLS.iter().map(|tool| {
        let command = Command::new(tool.name);
        if tool.previous_name == tool.name {
            command
        } else {
            command.alias(tool.previous_name)
        }
    }))
}

pub fn resolve(name: &OsStr) -> Option<fn(ToolArgs) -> ExitCode> {
    TOOLS
        .iter()
        .find(|tool| name == tool.name || name == tool.previous_name)
        .map(|tool| tool.dispatch)
}
