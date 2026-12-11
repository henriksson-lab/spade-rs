// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use super::config_common::{InfoTree, load};

#[derive(Clone, Copy, Debug)]
pub struct PacbioProcessor {
    pub internal_length_cutoff: usize,
    pub compression_cutoff: f64,
    pub path_limit_stretching: f64,
    pub path_limit_pressing: f64,
    pub max_path_in_dijkstra: usize,
    pub max_vertex_in_dijkstra: usize,
    pub rna_filtering: bool,
    pub long_seq_limit: usize,
    pub enable_gap_closing: bool,
    pub enable_fl_gap_closing: bool,
    pub pacbio_min_gap_quantity: usize,
    pub contigs_min_gap_quantity: usize,
    pub max_contigs_gap_length: usize,
    pub match_score: i8,
    pub mismatch: i8,
    pub gap_open: i8,
    pub gap_extend: i8,
    pub gap_open_second: i8,
    pub gap_extend_second: i8,
}

impl Default for PacbioProcessor {
    fn default() -> Self {
        Self {
            internal_length_cutoff: 200,
            compression_cutoff: 0.6,
            path_limit_stretching: 1.3,
            path_limit_pressing: 0.7,
            max_path_in_dijkstra: 15000,
            max_vertex_in_dijkstra: 2000,
            rna_filtering: false,
            long_seq_limit: 400,
            enable_gap_closing: true,
            enable_fl_gap_closing: true,
            pacbio_min_gap_quantity: 2,
            contigs_min_gap_quantity: 1,
            max_contigs_gap_length: 10000,
            match_score: 5,
            mismatch: -4,
            gap_open: -8,
            gap_extend: -6,
            gap_open_second: -10,
            gap_extend_second: -4,
        }
    }
}

impl PacbioProcessor {
    pub fn load(&mut self, tree: &InfoTree) -> io::Result<()> {
        load(
            &mut self.internal_length_cutoff,
            tree,
            "internal_length_cutoff",
            true,
        )?;
        load(
            &mut self.compression_cutoff,
            tree,
            "compression_cutoff",
            false,
        )?;
        load(
            &mut self.path_limit_stretching,
            tree,
            "path_limit_stretching",
            false,
        )?;
        load(
            &mut self.path_limit_pressing,
            tree,
            "path_limit_pressing",
            false,
        )?;
        load(
            &mut self.max_path_in_dijkstra,
            tree,
            "max_path_in_dijkstra",
            true,
        )?;
        load(
            &mut self.max_vertex_in_dijkstra,
            tree,
            "max_vertex_in_dijkstra",
            true,
        )?;
        load(&mut self.rna_filtering, tree, "rna_filtering", true)?;
        load(&mut self.long_seq_limit, tree, "long_seq_limit", true)?;
        load(
            &mut self.enable_gap_closing,
            tree,
            "enable_gap_closing",
            false,
        )?;
        load(
            &mut self.enable_fl_gap_closing,
            tree,
            "enable_fl_gap_closing",
            false,
        )?;
        load(
            &mut self.pacbio_min_gap_quantity,
            tree,
            "pacbio_min_gap_quantity",
            true,
        )?;
        load(
            &mut self.contigs_min_gap_quantity,
            tree,
            "contigs_min_gap_quantity",
            true,
        )?;
        load(
            &mut self.max_contigs_gap_length,
            tree,
            "max_contigs_gap_length",
            true,
        )?;
        load(&mut self.match_score, tree, "match", false)?;
        load(&mut self.mismatch, tree, "mismatch", false)?;
        load(&mut self.gap_open, tree, "gap_open", false)?;
        load(&mut self.gap_extend, tree, "gap_extend", false)?;
        load(&mut self.gap_open_second, tree, "gap_open_second", false)?;
        load(
            &mut self.gap_extend_second,
            tree,
            "gap_extend_second",
            false,
        )
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BwaAligner {
    pub min_contig_len: usize,
}
