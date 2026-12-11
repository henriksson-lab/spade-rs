pub mod bin_refinement;
pub mod cds_subgraphs;
pub mod mag_improve;
pub mod profile_storage;
pub mod stats;
pub mod stop_condon_finder;
pub mod subgraph_extraction;
pub mod unitig_coverage;

use std::io;
use std::path::Path;

use crate::common::pipeline::{
    graph_pack::{GraphPack, GraphPackOptions},
    graph_pack_helpers::ensure_basic_mapping,
};
use crate::common::toolchain::{edge_label_helper::EdgeLabelHelper, utils::load_graph_pack};

fn load_mapping_graph_pack(
    k: u32,
    graph_path: &Path,
    workdir: &Path,
    library_count: usize,
    threads: usize,
) -> io::Result<(GraphPack, EdgeLabelHelper)> {
    let mut pack = GraphPack::new(
        k,
        workdir,
        &[] as &[&[u8]],
        GraphPackOptions {
            library_count,
            flanking_range: 50,
            max_mapping_gap: 0,
            max_gap_diff: 0,
            nthreads: threads,
        },
        true,
    );
    let labels = EdgeLabelHelper::new(load_graph_pack(&mut pack, graph_path)?);
    pack.set_attached(pack.kmer_mapper_handler(), true);
    ensure_basic_mapping(&mut pack, true)?;
    Ok((pack, labels))
}
