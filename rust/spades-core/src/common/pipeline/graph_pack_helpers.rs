// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::visualization::position_filler::fill_pos;

use super::graph_pack::GraphPack;

pub fn fill_quality(pack: &GraphPack) {
    let substitutions = pack.kmer_mapper.view();
    pack.edge_quality.fill_genome(
        &pack.graph,
        &pack.edge_index,
        |kmer| substitutions.substitute(kmer),
        &pack.genome.get_sequence(),
    );
}

pub fn clear_quality(pack: &GraphPack) {
    pack.edge_quality.clear();
}

pub fn ensure_index(pack: &mut GraphPack) -> io::Result<()> {
    let handler = pack.edge_index_handler();
    if !pack.is_attached(handler) {
        pack.edge_index.clear();
        pack.edge_index.refill(&pack.graph)?;
        pack.set_attached(handler, true);
    }
    Ok(())
}

pub fn ensure_basic_mapping(pack: &mut GraphPack, check_mapper: bool) -> io::Result<()> {
    ensure_index(pack)?;
    if check_mapper {
        if !pack.is_attached(pack.kmer_mapper_handler()) {
            return Err(io::Error::other("k-mer mapper must be attached"));
        }
        pack.kmer_mapper.normalize();
    }
    Ok(())
}

pub fn ensure_quality(pack: &mut GraphPack) {
    let handler = pack.edge_quality_handler();
    if !pack.is_attached(handler) {
        clear_quality(pack);
        fill_quality(pack);
        pack.set_attached(handler, true);
    }
}

pub fn ensure_pos(pack: &mut GraphPack) -> io::Result<()> {
    pack.set_attached(pack.edge_positions_handler(), true);
    pack.edge_positions.clear();
    let reference = pack.genome.get_sequence();
    fill_pos(pack, &pack.genome.str(), b"ref0")?;
    fill_pos(
        pack,
        reference.reverse_complement().str().as_bytes(),
        b"ref1",
    )
}

pub fn ensure_debug_info(pack: &mut GraphPack) -> io::Result<()> {
    ensure_basic_mapping(pack, true)?;
    ensure_quality(pack);
    ensure_pos(pack)
}

pub fn init_rr_indices(pack: &mut GraphPack) {
    pack.clustered_indices.init(&pack.graph);
    pack.scaffolding_indices.init(&pack.graph);
}

pub fn clear_rr_indices_and_paths(pack: &mut GraphPack) {
    pack.unclustered_indices.clear();
    pack.clustered_indices.clear();
    pack.scaffolding_indices.clear();
    pack.long_reads.clear();
    pack.exspander_paths.clear();
}

pub fn detach_all(pack: &mut GraphPack) {
    pack.detach_all();
}

pub fn prepare_for_stage(pack: &mut GraphPack, _: Option<&str>) {
    pack.graph.core_mut().clear_state();
}

pub fn detach_edge_index(pack: &mut GraphPack) {
    pack.set_attached(pack.edge_index_handler(), false);
}
