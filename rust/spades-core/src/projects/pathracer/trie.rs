// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::HashMap, hash::Hash};

struct Node<C> {
    is_leaf: bool,
    children: HashMap<C, Box<Self>>,
}

impl<C: Copy + Eq + Hash> Node<C> {
    fn try_add(&mut self, collection: &[C]) -> bool {
        let mut node = self;
        for &cursor in collection {
            let Some(child) = node.try_add_one(cursor) else {
                return false;
            };
            if child.is_leaf {
                return false;
            }
            node = child;
        }
        if !node.children.is_empty() {
            return false;
        }
        node.is_leaf = true;
        true
    }

    fn try_add_one(&mut self, cursor: C) -> Option<&mut Self> {
        if self.is_leaf {
            return None;
        }
        Some(
            self.children
                .entry(cursor)
                .or_insert_with(|| Box::new(Self::default())),
        )
    }
}

impl<C> Default for Node<C> {
    fn default() -> Self {
        Self {
            is_leaf: false,
            children: HashMap::new(),
        }
    }
}

pub struct Trie<C> {
    node: Node<C>,
}

impl<C: Copy + Eq + Hash> Trie<C> {
    pub fn try_add(&mut self, path: &[C]) -> bool {
        self.node.try_add(path)
    }
}

impl<C> Default for Trie<C> {
    fn default() -> Self {
        Self {
            node: Node::default(),
        }
    }
}
