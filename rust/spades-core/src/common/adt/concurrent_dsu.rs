// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::atomic::{
    AtomicU64,
    Ordering::{Relaxed, SeqCst},
};

#[derive(Clone, Copy)]
struct SetEntry(u64);

impl SetEntry {
    const AUX_SHIFT: u32 = 61;
    const DATA_MASK: u64 = (1 << Self::AUX_SHIFT) - 1;
    const AUX_MASK: u64 = 3;
    const ROOT_MASK: u64 = 1 << 63;

    fn new(data: u64, aux: u64, root: bool) -> Self {
        Self(
            (data & Self::DATA_MASK)
                | ((aux & Self::AUX_MASK) << Self::AUX_SHIFT)
                | (u64::from(root) << 63),
        )
    }

    fn data(self) -> u64 {
        self.0 & Self::DATA_MASK
    }

    fn aux(self) -> u64 {
        (self.0 >> Self::AUX_SHIFT) & Self::AUX_MASK
    }

    fn root(self) -> bool {
        self.0 & Self::ROOT_MASK != 0
    }
}

/// Concurrent union by size, with a two-bit auxiliary value per node.
pub struct ConcurrentDsu {
    data: Vec<AtomicU64>,
}

impl ConcurrentDsu {
    pub fn new(size: usize) -> Self {
        assert!(size as u64 <= SetEntry::DATA_MASK);
        Self {
            data: (0..size)
                .map(|_| AtomicU64::new(SetEntry::new(1, 0, true).0))
                .collect(),
        }
    }

    pub fn unite(&self, mut x: usize, mut y: usize) {
        let (x_size, y_aux) = loop {
            x = self.find_set(x);
            y = self.find_set(y);
            if x == y {
                return;
            }

            let mut x_entry = SetEntry(self.data[x].load(SeqCst));
            let mut y_entry = SetEntry(self.data[y].load(SeqCst));
            if !x_entry.root() || !y_entry.root() {
                continue;
            }
            if (x_entry.data(), x) > (y_entry.data(), y) {
                std::mem::swap(&mut x, &mut y);
                std::mem::swap(&mut x_entry, &mut y_entry);
            }

            let new_x_entry = SetEntry::new(y as u64, x_entry.aux(), false);
            if self.data[x]
                .compare_exchange(x_entry.0, new_x_entry.0, SeqCst, SeqCst)
                .is_ok()
            {
                break (x_entry.data(), y_entry.aux());
            }
        };

        loop {
            y = self.find_set(y);
            let y_entry = SetEntry(self.data[y].load(SeqCst));
            if !y_entry.root() {
                continue;
            }
            let new_y_entry = SetEntry::new(x_size + y_entry.data(), y_aux, true);
            if self.data[y]
                .compare_exchange(y_entry.0, new_y_entry.0, SeqCst, SeqCst)
                .is_ok()
            {
                break;
            }
        }
    }

    pub fn set_size(&self, index: usize) -> usize {
        loop {
            let root = self.find_set(index);
            let entry = SetEntry(self.data[root].load(SeqCst));
            if entry.root() {
                return entry.data() as usize;
            }
        }
    }

    pub fn find_set(&self, mut x: usize) -> usize {
        let mut root = x;
        let mut root_entry = SetEntry(self.data[root].load(SeqCst));
        while !root_entry.root() {
            root = root_entry.data() as usize;
            root_entry = SetEntry(self.data[root].load(SeqCst));
        }

        while x != root {
            let entry = SetEntry(self.data[x].load(SeqCst));
            if entry.root() {
                break;
            }

            let new_entry = SetEntry::new(root as u64, entry.aux(), false);
            let observed = self.data[x]
                .compare_exchange_weak(entry.0, new_entry.0, SeqCst, SeqCst)
                .unwrap_or_else(|observed| observed);
            x = SetEntry(observed).data() as usize;
        }
        x
    }

    pub fn same(&self, mut x: usize, mut y: usize) -> bool {
        loop {
            x = self.find_set(x);
            y = self.find_set(y);
            if x == y {
                return true;
            }
            if SetEntry(self.data[x].load(SeqCst)).root() {
                return false;
            }
        }
    }

    pub fn num_sets(&self) -> usize {
        self.data
            .iter()
            .filter(|entry| SetEntry(entry.load(Relaxed)).root())
            .count()
    }

    pub fn is_root(&self, x: usize) -> bool {
        SetEntry(self.data[x].load(Relaxed)).root()
    }

    pub fn aux(&self, x: usize) -> u64 {
        SetEntry(self.data[x].load(Relaxed)).aux()
    }

    pub fn root_aux(&self, mut x: usize) -> u64 {
        loop {
            x = self.find_set(x);
            let entry = SetEntry(self.data[x].load(SeqCst));
            if entry.root() {
                return entry.aux();
            }
        }
    }

    pub fn set_aux(&self, x: usize, aux: u64) {
        loop {
            let entry = SetEntry(self.data[x].load(SeqCst));
            let new_entry = SetEntry::new(entry.data(), aux, entry.root());
            if self.data[x]
                .compare_exchange(entry.0, new_entry.0, SeqCst, SeqCst)
                .is_ok()
            {
                break;
            }
        }
    }

    pub fn set_root_aux(&self, mut x: usize, aux: u64) {
        loop {
            x = self.find_set(x);
            let entry = SetEntry(self.data[x].load(SeqCst));
            if !entry.root() {
                continue;
            }
            let new_entry = SetEntry::new(entry.data(), aux, true);
            if self.data[x]
                .compare_exchange(entry.0, new_entry.0, SeqCst, SeqCst)
                .is_ok()
            {
                break;
            }
        }
    }

    /// Writes consecutive cluster members and a companion file of cluster lengths.
    pub fn extract_to_file(&mut self, prefix: impl AsRef<Path>) -> io::Result<usize> {
        let prefix = prefix.as_ref();
        for x in 0..self.data.len() {
            self.find_set(x);
        }

        let mut sizes = HashMap::with_capacity(self.num_sets());
        for x in 0..self.data.len() {
            if self.is_root(x) {
                sizes.insert(x, 0_usize);
            }
        }
        for x in 0..self.data.len() {
            *sizes.get_mut(&self.parent(x)).expect("set root is present") += 1;
        }

        let mut offset = 0;
        for x in 0..self.data.len() {
            if self.is_root(x) {
                let entry = sizes.get_mut(&x).expect("set root is present");
                let next_offset = offset + *entry;
                *entry = offset;
                offset = next_offset;
            }
        }

        let mut output = vec![0_usize; offset];
        for x in 0..self.data.len() {
            let entry = sizes.get_mut(&self.parent(x)).expect("set root is present");
            output[*entry] = x;
            *entry += 1;
        }
        let mut members = BufWriter::new(File::create(prefix)?);
        members.write_all(bytemuck::cast_slice(&output))?;
        members.flush()?;

        let mut index_path = prefix.as_os_str().to_os_string();
        index_path.push(".idx");
        let mut index = BufWriter::new(File::create(index_path)?);
        let mut previous = 0;
        for x in 0..self.data.len() {
            if self.is_root(x) {
                let end = sizes[&x];
                index.write_all(&(end - previous).to_ne_bytes())?;
                previous = end;
            }
        }
        index.flush()?;
        Ok(sizes.len())
    }

    pub fn get_sets(&self, sets: &mut Vec<Vec<usize>>) {
        sets.resize_with(self.data.len(), Vec::new);
        for i in 0..self.data.len() {
            sets[self.find_set(i)].push(i);
        }
        sets.retain(|members| !members.is_empty());
    }

    fn parent(&self, x: usize) -> usize {
        let entry = SetEntry(self.data[x].load(SeqCst));
        if entry.root() {
            x
        } else {
            entry.data() as usize
        }
    }
}
