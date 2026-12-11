// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BinaryHeap, HashMap, HashSet};

use super::cursor::Cursor;

fn depth_subset_dirty_heap<C: Cursor>(
    initial: &[(C, usize)],
    context: &C::Context,
    forward: bool,
) -> Vec<C> {
    let mut visited = HashSet::new();
    let mut initial_map = HashMap::<C, usize>::new();
    for &(cursor, depth) in initial {
        let current = initial_map.entry(cursor).or_default();
        *current = (*current).max(depth);
    }

    let mut queue: BinaryHeap<_> = initial_map
        .into_iter()
        .map(|(cursor, depth)| (depth, cursor))
        .collect();
    path_log!("Initial queue size: {}", queue.len());
    let mut step = 0_usize;
    while let Some((depth, cursor)) = queue.pop() {
        if step.is_multiple_of(1_000_000) {
            path_log!(
                "Step {step}, queue size: {} depth: {depth} visited size: {}",
                queue.len(),
                visited.len()
            );
        }
        step += 1;

        if !visited.insert(cursor) {
            continue;
        }
        if depth > 0 {
            let adjacent = if forward {
                cursor.next(context)
            } else {
                cursor.prev(context)
            };
            for adjacent in adjacent {
                if !visited.contains(&adjacent) {
                    queue.push((depth - 1, adjacent));
                }
            }
        }
    }

    let mut result: Vec<_> = visited.into_iter().collect();
    result.sort_unstable();
    result
}

pub fn neighborhood<C: Cursor>(
    cursor: C,
    depth: usize,
    context: &C::Context,
    forward: bool,
) -> Vec<C> {
    depth_subset_dirty_heap(&[(cursor, depth)], context, forward)
}

pub fn neighborhood_from_cursors<C: Cursor>(
    initial: &[(C, usize)],
    context: &C::Context,
    forward: bool,
) -> Vec<C> {
    depth_subset_dirty_heap(initial, context, forward)
}
