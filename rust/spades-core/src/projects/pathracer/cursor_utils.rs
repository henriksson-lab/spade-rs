// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::cursor::Cursor;

pub fn vertex_cursors<C: Cursor>(cursors: &[C], context: &C::Context) -> HashSet<C> {
    let mut result = HashSet::new();
    for &cursor in cursors {
        assert!(!cursor.is_empty());
        if cursor.prev(context).len() != 1 || cursor.next(context).len() != 1 {
            result.insert(cursor);
        }
    }

    path_log!("Isolated loops detection");
    let mut processed = HashSet::new();
    for &cursor in cursors {
        if result.contains(&cursor) || processed.contains(&cursor) {
            continue;
        }
        let mut previous = cursor;
        while !result.contains(&previous) && processed.insert(previous) {
            previous = previous.prev(context)[0];
        }
        if previous == cursor {
            path_log!("Isolated loop detected");
            result.insert(cursor);
        }
    }
    result
}

pub fn extract_leftmost_cursors<C: Cursor>(
    cursors: &HashSet<C>,
    vertices: &HashSet<C>,
    context: &C::Context,
) -> Vec<C> {
    let mut result = Vec::new();
    for &cursor in cursors {
        assert!(!cursor.is_empty());
        if vertices.contains(&cursor) {
            result.push(cursor);
            continue;
        }

        let mut previous = cursor;
        loop {
            let adjacent = previous.prev(context);
            assert!(adjacent.len() == 1 && previous.next(context).len() == 1);
            previous = adjacent[0];
            if cursors.contains(&previous) || vertices.contains(&previous) {
                break;
            }
        }

        if !cursors.contains(&previous) {
            result.push(cursor);
        }
    }
    result.sort_unstable();
    result
}

pub struct CompressedEdge<C> {
    pub end: C,
    pub letters: Vec<(u8, usize)>,
}

impl<C> CompressedEdge<C> {
    pub fn emission_fee(&self, code: impl Fn(u8) -> usize, emission_fees: &[f64]) -> f64 {
        self.letters
            .iter()
            .map(|&(letter, count)| count as f64 * emission_fees[code(letter)])
            .sum()
    }

    pub fn length(&self) -> usize {
        self.letters.iter().map(|&(_, count)| count).sum()
    }
}

pub fn ultra_compression<C: Cursor>(
    vertices: &HashSet<C>,
    context: &C::Context,
) -> HashMap<C, Vec<CompressedEdge<C>>> {
    let mut outgoing = HashMap::<_, Vec<_>>::new();
    for &cursor in vertices {
        for mut next in cursor.next(context) {
            let mut letters = BTreeMap::<_, usize>::new();
            loop {
                *letters.entry(next.letter(context)).or_default() += 1;
                if vertices.contains(&next) {
                    break;
                }
                next = next.next(context)[0];
            }
            outgoing.entry(cursor).or_default().push(CompressedEdge {
                end: next,
                letters: letters.into_iter().collect(),
            });
        }
    }
    outgoing
}
