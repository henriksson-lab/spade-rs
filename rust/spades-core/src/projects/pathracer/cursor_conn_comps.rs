// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashMap;

use crate::common::adt::concurrent_dsu::ConcurrentDsu;

use super::cursor::Cursor;

pub fn fake_cursor_connected_components<C: Cursor>(cursors: &[C], _: &C::Context) -> Vec<Vec<C>> {
    if cursors.is_empty() {
        Vec::new()
    } else {
        vec![cursors.to_vec()]
    }
}

pub fn cursor_connected_components<C: Cursor>(cursors: &[C], context: &C::Context) -> Vec<Vec<C>> {
    let dsu = ConcurrentDsu::new(cursors.len());
    let cursor_ids: HashMap<_, _> = cursors
        .iter()
        .copied()
        .enumerate()
        .map(|(id, cursor)| (cursor, id))
        .collect();

    for (id, &cursor) in cursors.iter().enumerate() {
        if cursor_ids[&cursor] != id {
            continue;
        }
        for adjacent in cursor.next(context).into_iter().chain(cursor.prev(context)) {
            if let Some(&adj_id) = cursor_ids.get(&adjacent) {
                dsu.unite(id, adj_id);
            }
        }
    }

    let mut component_ids = Vec::new();
    dsu.get_sets(&mut component_ids);
    component_ids
        .into_iter()
        .map(|ids| ids.into_iter().map(|id| cursors[id]).collect())
        .collect()
}
