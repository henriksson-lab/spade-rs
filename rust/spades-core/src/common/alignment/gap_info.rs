// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt;
use std::io::{self, Read, Write};

use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::io::binary::Serializer;
use crate::common::io::reads::single_read::{SingleRead, SingleReadSeq};
use crate::common::sequence::sequence::Sequence;

pub trait GapRead {
    fn size(&self) -> usize;
    fn subseq(&self, start: usize, end: usize) -> Sequence;
}

impl GapRead for SingleRead {
    fn size(&self) -> usize {
        self.size()
    }

    fn subseq(&self, start: usize, end: usize) -> Sequence {
        assert!(end > start);
        match self.substr(start, end, true) {
            Ok(subread) if subread.is_valid() => subread.sequence(false),
            _ => Sequence::default(),
        }
    }
}

impl GapRead for SingleReadSeq {
    fn size(&self) -> usize {
        self.size()
    }

    fn subseq(&self, start: usize, end: usize) -> Sequence {
        self.sequence().subseq(start, end)
    }
}

impl GapRead for Sequence {
    fn size(&self) -> usize {
        self.size()
    }

    fn subseq(&self, start: usize, end: usize) -> Sequence {
        self.subseq(start, end)
    }
}

pub fn subseq(read: &(impl GapRead + ?Sized), start: usize, end: usize) -> Sequence {
    read.subseq(start, end)
}

#[derive(Clone, Eq, Ord, PartialEq, PartialOrd)]
pub struct GapDescription {
    left: EdgeId,
    right: EdgeId,
    left_trim: usize,
    right_trim: usize,
    estimated_dist: i32,
    filling_seq: Option<Sequence>,
}

impl GapDescription {
    pub const INVALID_GAP: i32 = i32::MIN;

    pub fn new(
        left: EdgeId,
        right: EdgeId,
        estimated_dist: i32,
        left_trim: usize,
        right_trim: usize,
    ) -> Self {
        Self {
            left,
            right,
            left_trim,
            right_trim,
            estimated_dist,
            filling_seq: None,
        }
    }

    pub fn with_filling(
        left: EdgeId,
        right: EdgeId,
        filling_seq: Sequence,
        left_trim: usize,
        right_trim: usize,
    ) -> Self {
        Self {
            left,
            right,
            left_trim,
            right_trim,
            estimated_dist: filling_seq.size() as i32,
            filling_seq: Some(filling_seq),
        }
    }

    pub fn left(&self) -> EdgeId {
        self.left
    }

    pub fn right(&self) -> EdgeId {
        self.right
    }

    pub fn left_trim(&self) -> usize {
        self.left_trim
    }

    pub fn right_trim(&self) -> usize {
        self.right_trim
    }

    pub fn no_trim(&self) -> bool {
        self.left_trim == 0 && self.right_trim == 0
    }

    pub fn estimated_dist(&self) -> i32 {
        self.estimated_dist
    }

    pub fn has_filling(&self) -> bool {
        self.filling_seq.is_some()
    }

    pub fn filling_seq(&self) -> &Sequence {
        self.filling_seq
            .as_ref()
            .expect("gap has a filling sequence")
    }

    pub fn set_left(&mut self, edge: EdgeId) {
        self.left = edge;
    }

    pub fn set_right(&mut self, edge: EdgeId) {
        self.right = edge;
    }

    pub fn set_estimated_dist(&mut self, dist: i32) {
        assert!(!self.has_filling(), "filling sequence specified");
        self.estimated_dist = dist;
    }

    pub fn set_filling_seq(&mut self, sequence: Sequence) {
        self.estimated_dist = sequence.size() as i32;
        self.filling_seq = Some(sequence);
    }

    pub fn conjugate(&self, graph: &PositionGraph) -> Self {
        Self {
            left: graph.conjugate_edge(self.right),
            right: graph.conjugate_edge(self.left),
            left_trim: self.right_trim,
            right_trim: self.left_trim,
            estimated_dist: self.estimated_dist,
            filling_seq: self.filling_seq.as_ref().map(Sequence::reverse_complement),
        }
    }

    pub fn str(&self, graph: &PositionGraph) -> String {
        let sequence = self
            .filling_seq
            .as_ref()
            .map_or_else(|| "no_sequence".to_owned(), Sequence::str);
        format!(
            "left: {}; right: {}; estimated distance : {}; left trim: {}; right trim: {}; sequence {sequence}\n",
            graph.edge_str(self.left),
            graph.edge_str(self.right),
            self.estimated_dist,
            self.left_trim,
            self.right_trim,
        )
    }
}

impl fmt::Debug for GapDescription {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("GapDescription")
            .field("left", &self.left)
            .field("right", &self.right)
            .field("estimated_dist", &self.estimated_dist)
            .field("left_trim", &self.left_trim)
            .field("right_trim", &self.right_trim)
            .field("filling_seq", &self.filling_seq.as_ref().map(Sequence::str))
            .finish()
    }
}

impl Default for GapDescription {
    fn default() -> Self {
        Self::new(EdgeId::NONE, EdgeId::NONE, Self::INVALID_GAP, 0, 0)
    }
}

impl Serializer for GapDescription {
    fn write<W: Write + ?Sized>(&self, mut stream: &mut W) -> io::Result<()> {
        self.left.write(stream)?;
        self.right.write(stream)?;
        self.estimated_dist.write(stream)?;
        self.left_trim.write(stream)?;
        self.right_trim.write(stream)?;
        self.has_filling().write(stream)?;
        if let Some(sequence) = &self.filling_seq
            && !sequence.bin_write(&mut stream)
        {
            return Err(io::Error::other("write gap filling sequence"));
        }
        Ok(())
    }

    fn read<R: Read + ?Sized>(mut stream: &mut R) -> io::Result<Self> {
        let left = EdgeId::read(stream)?;
        let right = EdgeId::read(stream)?;
        let estimated_dist = i32::read(stream)?;
        let left_trim = usize::read(stream)?;
        let right_trim = usize::read(stream)?;
        let filling_seq = if bool::read(stream)? {
            let mut sequence = Sequence::default();
            if !sequence.bin_read(&mut stream) {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "read gap filling sequence",
                ));
            }
            Some(sequence)
        } else {
            None
        };
        Ok(Self {
            left,
            right,
            estimated_dist,
            left_trim,
            right_trim,
            filling_seq,
        })
    }
}

pub fn create_gap_info_try_fix_overlap(
    graph: &PositionGraph,
    read: &(impl GapRead + ?Sized),
    mut seq_start: usize,
    mut seq_end: usize,
    left: EdgeId,
    mut left_offset: usize,
    right: EdgeId,
    mut right_offset: usize,
) -> GapDescription {
    let left_length = graph.edge_length(left);
    let right_length = graph.edge_length(right);
    assert!(left_offset > 0 && left_offset <= left_length && right_offset < right_length);

    if seq_start >= seq_end {
        let overlap = seq_start - seq_end + 1;
        let shift = overlap.min(left_offset - 1);
        assert!(seq_start >= shift);
        seq_start -= shift;
        left_offset -= shift;
    }

    if seq_start >= seq_end {
        let overlap = seq_start - seq_end + 1;
        let shift = overlap.min(right_length - right_offset - 1);
        seq_end += shift;
        assert!(seq_end <= read.size());
        right_offset += shift;
    }

    if seq_start < seq_end {
        let sequence = subseq(read, seq_start, seq_end);
        if sequence.size() != 0 {
            assert!(left_offset > 0 && left_offset <= left_length && right_offset < right_length);
            return GapDescription::with_filling(
                left,
                right,
                sequence,
                left_length - left_offset,
                right_offset,
            );
        }
    }
    GapDescription::default()
}
