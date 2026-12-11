// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt::Display;

use crate::common::assembly_graph::core::graph::EdgeId;

use super::{
    aa_cursor::AAGraphCursor, cursor::Cursor, debruijn_graph_cursor::DebruijnGraphCursor,
    pathtree::PathCursor, restricted_cursor::OptimizedRestrictedGraphCursor,
    reversed_cursor::ReversedGraphCursor, string_cursor::StringCursor,
};

pub fn in_vector<T: PartialEq>(value: &T, entries: &[T]) -> bool {
    entries.contains(value)
}

pub fn check_cursor_symmetry<C: Cursor + Display>(cursor: C, context: &C::Context) -> bool {
    for next in cursor.next(context) {
        let prevs = next.prev(context);
        if !in_vector(&cursor, &prevs) {
            path_log!(
                "{cursor}, next: {next}, prevs: {}",
                format_neighbors(&prevs)
            );
            return false;
        }
    }
    for previous in cursor.prev(context) {
        let nexts = previous.next(context);
        if !in_vector(&cursor, &nexts) {
            path_log!(
                "{cursor}, prev {previous}, nexts: {}",
                format_neighbors(&nexts)
            );
            return false;
        }
    }
    true
}

fn format_neighbors<C: Display>(neighbors: &[C]) -> String {
    neighbors
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}

pub fn check_path_continuity<C: Cursor>(path: &[C], context: &C::Context) -> bool {
    path.windows(2).all(|pair| {
        in_vector(&pair[1], &pair[0].next(context)) && in_vector(&pair[0], &pair[1].prev(context))
    })
}

pub fn to_nucl_path<C: PathCursor>(path: &[C], context: &C::Context) -> Vec<C::Nucleotide> {
    let mut result = Vec::new();
    for &cursor in path {
        cursor.extend_nucl_path(context, &mut result);
    }
    result
}

pub trait EdgeCursor: Cursor {
    type EdgeId: Copy + Eq;

    fn edge(self) -> Self::EdgeId;
    fn position(self) -> usize;
}

impl EdgeCursor for DebruijnGraphCursor {
    type EdgeId = EdgeId;

    fn edge(self) -> Self::EdgeId {
        DebruijnGraphCursor::edge(self)
    }

    fn position(self) -> usize {
        DebruijnGraphCursor::position(self)
    }
}

impl EdgeCursor for StringCursor {
    type EdgeId = usize;

    fn edge(self) -> Self::EdgeId {
        StringCursor::edge(self)
    }

    fn position(self) -> usize {
        StringCursor::position(self)
    }
}

impl<C: EdgeCursor> EdgeCursor for ReversedGraphCursor<C> {
    type EdgeId = C::EdgeId;

    fn edge(self) -> Self::EdgeId {
        self.0.edge()
    }

    fn position(self) -> usize {
        self.0.position()
    }
}

impl<'a, C: EdgeCursor + 'a> EdgeCursor for OptimizedRestrictedGraphCursor<'a, C>
where
    C::Context: 'a,
{
    type EdgeId = C::EdgeId;

    fn edge(self) -> Self::EdgeId {
        self.inner.edge()
    }

    fn position(self) -> usize {
        self.inner.position()
    }
}

pub fn to_path<C: EdgeCursor>(cursors: &[C]) -> Vec<C::EdgeId> {
    let mut path = Vec::new();
    let mut previous_position = 0;
    for &cursor in cursors {
        let edge = cursor.edge();
        let position = cursor.position();
        if path.last() != Some(&edge) || previous_position >= position {
            path.push(edge);
        }
        previous_position = position;
    }
    path
}

pub fn aa_to_path<C: EdgeCursor>(
    cursors: &[AAGraphCursor<C>],
    context: &C::Context,
) -> Vec<C::EdgeId> {
    to_path(&to_nucl_path(cursors, context))
}
