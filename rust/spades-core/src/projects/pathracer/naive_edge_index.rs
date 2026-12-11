// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use xxhash_rust::xxh3::xxh3_64;

use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::sequence::aa::translate;

use super::aa_cursor::make_aa_cursors;
use super::cursor::Cursor;
use super::debruijn_graph_cursor::{DebruijnGraphCursor, IdHolder};

#[derive(Default)]
pub struct NaiveEdgeIndex {
    index: Vec<Vec<IdHolder>>,
    k: usize,
}

impl NaiveEdgeIndex {
    const SIZE: usize = 1 << 20;

    fn hash(kmer: &[u8]) -> usize {
        xxh3_64(kmer) as usize % Self::SIZE
    }

    pub fn build_nt(&mut self, graph: &PositionGraph, k: usize) {
        assert!(k > 0);
        self.index.clear();
        self.index.resize_with(Self::SIZE, Vec::new);
        self.k = k;
        for (count, edge) in graph.edges().enumerate() {
            if count.is_multiple_of(100_000) {
                path_log!("{count} edges processed");
            }
            let sequence = graph.edge_data(edge).nucls().str();
            assert!(sequence.len() >= k);
            for (i, kmer) in sequence.as_bytes().windows(k).enumerate() {
                self.index[Self::hash(kmer)].push(IdHolder::new(edge, i));
            }
        }
    }

    pub fn build_aa(&mut self, graph: &PositionGraph, k: usize) {
        assert!(k > 0);
        self.index.clear();
        self.index.resize_with(Self::SIZE, Vec::new);
        self.k = k;
        for (count, edge) in graph.edges().enumerate() {
            if count.is_multiple_of(100_000) {
                path_log!("{count} edges processed");
            }
            let sequence = graph.edge_data(edge).nucls().str();
            for shift in 0..3 {
                let Some(frame) = sequence.as_bytes().get(shift..) else {
                    break;
                };
                let translated = translate(frame);
                for (i, kmer) in translated.as_bytes().windows(k).enumerate() {
                    self.index[Self::hash(kmer)].push(IdHolder::new(edge, 3 * i + shift));
                }
            }
        }
    }

    pub fn candidates(&self, kmer: &[u8]) -> &[IdHolder] {
        &self.index[Self::hash(kmer)]
    }

    pub fn has_nt(&self, sequence: &[u8], graph: &PositionGraph) -> usize {
        let cursors = self
            .candidates(&sequence[..self.k])
            .iter()
            .map(|&holder| DebruijnGraphCursor::new(holder.e(), holder.pos()))
            .collect();
        Self::check(sequence, cursors, graph)
    }

    pub fn has_aa(&self, sequence: &[u8], graph: &PositionGraph) -> usize {
        let cursors = self
            .candidates(&sequence[..self.k])
            .iter()
            .flat_map(|&holder| {
                make_aa_cursors(&[DebruijnGraphCursor::new(holder.e(), holder.pos())], graph)
            })
            .collect();
        Self::check(sequence, cursors, graph)
    }

    pub fn k(&self) -> usize {
        self.k
    }

    fn check<C: Cursor>(sequence: &[u8], mut cursors: Vec<C>, context: &C::Context) -> usize {
        for (i, &letter) in sequence.iter().enumerate() {
            cursors.retain(|cursor| cursor.letter(context) == letter);
            if i + 1 != sequence.len() {
                cursors = cursors
                    .into_iter()
                    .flat_map(|cursor| cursor.next(context))
                    .collect();
            }
        }
        cursors.len()
    }
}
