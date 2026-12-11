// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{HashMap, HashSet};

use super::cursor::Cursor;

pub struct Depth<C> {
    depths: HashMap<C, f64>,
    max_stack_size: usize,
}

impl<C: Cursor> Depth<C> {
    pub fn depth_at_least(&mut self, cursor: C, required: f64, context: &C::Context) -> bool {
        self.depth(cursor, context) >= required
    }

    pub fn depth(&mut self, cursor: C, context: &C::Context) -> f64 {
        let mut stack = HashSet::new();
        let depth = self.get_depth(cursor, &mut stack, context);
        debug_assert!(stack.is_empty());
        depth
    }

    pub fn max_stack_size(&self) -> usize {
        self.max_stack_size
    }

    fn get_depth(&mut self, cursor: C, stack: &mut HashSet<C>, context: &C::Context) -> f64 {
        if let Some(&depth) = self.depths.get(&cursor) {
            return depth;
        }
        let depth = if cursor.is_empty() {
            f64::INFINITY
        } else if matches!(cursor.letter(context), b'*' | b'X') {
            0.0
        } else if !stack.insert(cursor) {
            f64::INFINITY
        } else {
            self.max_stack_size = self.max_stack_size.max(stack.len());
            let mut max_child: f64 = 0.0;
            for child in cursor.next(context) {
                max_child = max_child.max(self.get_depth(child, stack, context));
            }
            stack.remove(&cursor);
            1.0 + max_child
        };
        self.depths.insert(cursor, depth);
        depth
    }
}

impl<C> Default for Depth<C> {
    fn default() -> Self {
        Self {
            depths: HashMap::new(),
            max_stack_size: 0,
        }
    }
}

pub struct DepthInt<C> {
    depths: HashMap<C, usize>,
    max_stack_size: usize,
}

impl<C: Cursor> DepthInt<C> {
    pub const INF: usize = usize::MAX;

    pub fn new() -> Self {
        Self {
            depths: HashMap::from([(C::default(), Self::INF)]),
            max_stack_size: 0,
        }
    }

    pub fn depth_at_least(&mut self, cursor: C, required: f64, context: &C::Context) -> bool {
        self.depth(cursor, context) as f64 >= required
    }

    pub fn depth(&mut self, cursor: C, context: &C::Context) -> usize {
        match self.depths.get(&cursor) {
            Some(&depth) => depth,
            None => self.get_depth_non_rec(cursor, context),
        }
    }

    pub fn max_stack_size(&self) -> usize {
        self.max_stack_size
    }

    fn get_depth_non_rec(&mut self, initial: C, context: &C::Context) -> usize {
        let mut stack = vec![initial];
        while let Some(&cursor) = stack.last() {
            self.max_stack_size = self.max_stack_size.max(stack.len());
            if cursor.is_empty() {
                self.depths.insert(cursor, Self::INF);
                stack.pop();
                continue;
            }
            if matches!(cursor.letter(context), b'*' | b'X') {
                self.depths.insert(cursor, 0);
                stack.pop();
                continue;
            }

            let mut max_child = 0;
            let mut unknown_children = 0;
            for child in cursor.next(context) {
                if let Some(&depth) = self.depths.get(&child) {
                    max_child = max_child.max(depth);
                    if max_child == Self::INF {
                        break;
                    }
                } else {
                    stack.push(child);
                    unknown_children += 1;
                }
            }

            if unknown_children == 0 || max_child == Self::INF {
                stack.truncate(stack.len() - unknown_children - 1);
                self.depths.insert(cursor, max_child.saturating_add(1));
            } else {
                // A re-encountered active vertex indicates a cycle of unbounded depth.
                self.depths.insert(cursor, Self::INF);
            }
        }
        self.depths[&initial]
    }
}

impl<C: Cursor> Default for DepthInt<C> {
    fn default() -> Self {
        Self::new()
    }
}

pub struct DummyDepthAtLeast;

impl DummyDepthAtLeast {
    pub fn depth_at_least<C: Cursor>(&self, _: C, _: f64, _: &C::Context) -> bool {
        true
    }
}

#[derive(Clone, Copy)]
struct Estimation {
    value: usize,
    exact: bool,
}

pub struct DepthAtLeast<C> {
    depths: HashMap<C, Estimation>,
    max_stack_size: usize,
}

impl<C: Cursor> DepthAtLeast<C> {
    pub const STACK_LIMIT: usize = 50_000;
    pub const INF: usize = usize::MAX;

    pub fn depth_at_least(&mut self, cursor: C, required: f64, context: &C::Context) -> bool {
        required <= 0.0 || self.depth_at_least_int(cursor, required.ceil() as usize, context)
    }

    pub fn depth_at_least_int(&mut self, cursor: C, required: usize, context: &C::Context) -> bool {
        if required == 0 {
            return true;
        }
        if let Some(&cached) = self.depths.get(&cursor) {
            if cached.value >= required {
                return true;
            }
            if cached.exact {
                return false;
            }
        }

        let limit = (2 * required).max(10);
        assert!(limit <= Self::STACK_LIMIT);
        let mut stack = HashSet::new();
        self.get_depth(cursor, &mut stack, limit, context);
        debug_assert!(stack.is_empty());
        self.depth_at_least_int(cursor, required, context)
    }

    pub fn max_stack_size(&self) -> usize {
        self.max_stack_size
    }

    fn get_depth(
        &mut self,
        cursor: C,
        stack: &mut HashSet<C>,
        remaining: usize,
        context: &C::Context,
    ) -> Estimation {
        let estimate = if cursor.is_empty() {
            Estimation {
                value: Self::INF,
                exact: true,
            }
        } else if let Some(&cached) = self.depths.get(&cursor)
            && (cached.exact || cached.value > remaining)
        {
            return cached;
        } else if matches!(cursor.letter(context), b'*' | b'X') {
            Estimation {
                value: 0,
                exact: true,
            }
        } else if stack.contains(&cursor) {
            Estimation {
                value: Self::INF,
                exact: true,
            }
        } else if remaining == 0 {
            Estimation {
                value: 1,
                exact: false,
            }
        } else {
            stack.insert(cursor);
            self.max_stack_size = self.max_stack_size.max(stack.len());
            let mut max_child = 0;
            let mut exact = true;
            for child in cursor.next(context) {
                let child = self.get_depth(child, stack, remaining - 1, context);
                max_child = max_child.max(child.value);
                exact &= child.exact;
            }
            stack.remove(&cursor);
            Estimation {
                value: max_child.saturating_add(1),
                exact: exact || max_child == Self::INF,
            }
        };
        self.depths.insert(cursor, estimate);
        estimate
    }
}

impl<C> Default for DepthAtLeast<C> {
    fn default() -> Self {
        Self {
            depths: HashMap::new(),
            max_stack_size: 0,
        }
    }
}
