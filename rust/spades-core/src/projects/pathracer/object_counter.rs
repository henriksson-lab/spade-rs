// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

#[derive(Default)]
pub struct ObjectCounts {
    maximum: AtomicUsize,
    copied: AtomicUsize,
    current: AtomicUsize,
    constructed: AtomicUsize,
}

impl ObjectCounts {
    pub const fn new() -> Self {
        Self {
            maximum: AtomicUsize::new(0),
            copied: AtomicUsize::new(0),
            current: AtomicUsize::new(0),
            constructed: AtomicUsize::new(0),
        }
    }

    pub fn object_count_max(&self) -> usize {
        self.maximum.load(Relaxed)
    }

    pub fn object_count_moved(&self) -> usize {
        // A Rust move transfers an existing object without constructing another.
        0
    }

    pub fn object_count_copied(&self) -> usize {
        self.copied.load(Relaxed)
    }

    pub fn object_count_current(&self) -> usize {
        self.current.load(Relaxed)
    }

    pub fn object_count_constructed(&self) -> usize {
        self.constructed.load(Relaxed)
    }
}

pub struct ObjectCounter<'a> {
    counts: &'a ObjectCounts,
}

impl<'a> ObjectCounter<'a> {
    pub fn new(counts: &'a ObjectCounts) -> Self {
        counts.constructed.fetch_add(1, Relaxed);
        let current = counts.current.fetch_add(1, Relaxed) + 1;
        counts.maximum.fetch_max(current, Relaxed);
        Self { counts }
    }
}

impl Clone for ObjectCounter<'_> {
    fn clone(&self) -> Self {
        self.counts.copied.fetch_add(1, Relaxed);
        Self::new(self.counts)
    }
}

impl Drop for ObjectCounter<'_> {
    fn drop(&mut self) {
        self.counts.current.fetch_sub(1, Relaxed);
    }
}
