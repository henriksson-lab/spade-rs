// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::io::binary::{Serializer, bin_read, bin_write};
use std::io::{self, Read, Write};
use std::{cmp::Ordering, fmt};

use crate::common::assembly_graph::{
    core::graph::EdgeId, index::edge_position_index::PositionGraph,
};
use crate::common::sequence::nucl::nucl2;

use super::cursor::Cursor;
use super::utils::{NativeCursorHash, hash_size_t_pair};

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct IdHolder(u64);

impl IdHolder {
    pub const ID_LEN: u32 = 26;
    pub const POS_LEN: u32 = 38;
    pub const ID_MASK: u64 = (1 << Self::ID_LEN) - 1;
    pub const POS_MASK: u64 = (1 << Self::POS_LEN) - 1;

    pub fn new(id: EdgeId, position: usize) -> Self {
        Self((id.int_id() & Self::ID_MASK) | ((position as u64 & Self::POS_MASK) << Self::ID_LEN))
    }

    pub fn is_valid(self) -> bool {
        self.e().int_id() != Self::ID_MASK && self.pos() as u64 != Self::POS_MASK
    }

    pub fn e(self) -> EdgeId {
        EdgeId::new(self.0 & Self::ID_MASK)
    }

    pub fn pos(self) -> usize {
        (self.0 >> Self::ID_LEN) as usize
    }
}

impl Default for IdHolder {
    fn default() -> Self {
        Self(u64::MAX)
    }
}

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Default, Eq, Hash, PartialEq)]
pub struct DebruijnGraphCursor {
    holder: IdHolder,
}

impl DebruijnGraphCursor {
    pub fn new(edge: EdgeId, position: usize) -> Self {
        Self {
            holder: IdHolder::new(edge, position),
        }
    }

    pub fn edge(self) -> EdgeId {
        self.holder.e()
    }

    pub fn position(self) -> usize {
        self.holder.pos()
    }

    pub fn get_cursors(graph: &PositionGraph, edge: EdgeId, position: usize) -> Vec<Self> {
        let cursor = Self::new(edge, position);
        let mut cursors = Vec::new();
        cursor.generate_normalized_cursors(graph, &mut cursors);
        cursors
    }

    pub fn all(graph: &PositionGraph) -> Vec<Self> {
        let k = graph.master().k() as usize;
        let mut cursors = Vec::new();
        for edge in graph.edges() {
            for position in 0..graph.edge_length(edge) + k {
                let mut cursor = Self::new(edge, position);
                cursor.normalize_prefix_to_suffix(graph);
                cursors.push(cursor);
            }
        }
        cursors
    }

    fn normalize_prefix_to_suffix(&mut self, graph: &PositionGraph) {
        let k = graph.master().k() as usize;
        while self.position() < k {
            let Some(edge) = graph.incoming_edges(graph.edge_start(self.edge())).next() else {
                break;
            };
            self.holder = IdHolder::new(edge, graph.edge_length(self.edge()) + self.position());
        }
    }

    fn generate_normalized_cursors(self, graph: &PositionGraph, cursors: &mut Vec<Self>) {
        let start = graph.edge_start(self.edge());
        if self.position() < graph.master().k() as usize && graph.incoming_edge_count(start) != 0 {
            for edge in graph.incoming_edges(start) {
                let cursor = Self::new(edge, graph.edge_length(edge) + self.position());
                cursor.generate_normalized_cursors(graph, cursors);
            }
        } else {
            cursors.push(self);
        }
    }
}

impl Cursor for DebruijnGraphCursor {
    type Context = PositionGraph;

    fn letter(self, graph: &Self::Context) -> u8 {
        nucl2(graph.edge_data(self.edge()).nucls().get(self.position()))
    }

    fn is_empty(self) -> bool {
        !self.holder.is_valid()
    }

    fn prev(self, graph: &Self::Context) -> Vec<Self> {
        let start = graph.edge_start(self.edge());
        let incoming_count = graph.incoming_edge_count(start);
        let position = self.position();
        let k = graph.master().k() as usize;

        if position == 0 && incoming_count == 0 {
            return Vec::new();
        }
        if position != k || incoming_count == 0 {
            return vec![Self::new(self.edge(), position.wrapping_sub(1))];
        }

        graph
            .incoming_edges(start)
            .map(|edge| Self::new(edge, graph.edge_length(edge) + k - 1))
            .collect()
    }

    fn next(self, graph: &Self::Context) -> Vec<Self> {
        let k = graph.master().k() as usize;
        let next_position = self.position() + 1;
        let sequence_length = graph.edge_length(self.edge()) + k;
        if next_position < sequence_length {
            return vec![Self::new(self.edge(), next_position)];
        }

        debug_assert_eq!(next_position, sequence_length);
        graph
            .outgoing_edges(graph.edge_end(self.edge()))
            .map(|edge| Self::new(edge, k))
            .collect()
    }
}

impl Ord for DebruijnGraphCursor {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.edge(), self.position()).cmp(&(other.edge(), other.position()))
    }
}

impl PartialOrd for DebruijnGraphCursor {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for DebruijnGraphCursor {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_empty() {
            out.write_str("(@)")
        } else {
            write!(out, "({}, {})", self.edge(), self.position())
        }
    }
}

impl NativeCursorHash for DebruijnGraphCursor {
    fn native_hash(&self) -> usize {
        hash_size_t_pair(self.edge().int_id() as usize, self.position())
    }
}

impl Serializer for IdHolder {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &(self.e().int_id(), self.pos() as u64))
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let (id, pos): (u64, u64) = bin_read(stream)?;
        if id > Self::ID_MASK || pos > Self::POS_MASK {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid packed graph cursor fields",
            ));
        }
        Ok(Self::new(EdgeId::new(id), pos as usize))
    }
}

impl Serializer for DebruijnGraphCursor {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.holder.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Self {
            holder: IdHolder::read(stream)?,
        })
    }
}
