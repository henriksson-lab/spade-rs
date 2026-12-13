use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::slots::bitselect;
use super::{QuotientFilter, bitmask};

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Entry {
    pub key: u64,
    pub value: u64,
    pub count: u64,
}

/// Cursor for the native qfi functions. The cursor holds positions and can
/// move without borrowing the filter for its entire lifetime.
pub struct Qfi {
    run: usize,
    current: usize,
}

impl Qfi {
    pub fn end(&self, filter: &QuotientFilter) -> bool {
        self.current >= filter.metadata.xnslots as usize
    }

    /// Native qfi_get increments the filter's accounting on every call.
    pub fn get(&self, filter: &mut QuotientFilter) -> Option<Entry> {
        let entry = self.entry(filter)?;
        filter.metadata.ndistinct_elts = filter.metadata.ndistinct_elts.wrapping_add(1);
        filter.metadata.nelts = filter.metadata.nelts.wrapping_add(entry.count);
        filter.update_mapped_metadata();
        Some(entry)
    }

    fn entry(&self, filter: &QuotientFilter) -> Option<Entry> {
        if self.end(filter) {
            return None;
        }
        let (remainder, count, _) = filter.decode_counter(self.current);
        Some(Entry {
            key: (self.run as u64) << filter.metadata.width() | remainder,
            value: 0,
            count,
        })
    }

    pub fn advance(&mut self, filter: &QuotientFilter) -> bool {
        if self.end(filter) {
            return false;
        }
        let (_, _, last) = filter.decode_counter(self.current);
        self.current = last + 1;
        if filter.is_runend(last) {
            if let Some(run) = filter.next_run(self.run + 1) {
                self.run = run;
                self.current = self.current.max(run);
            } else {
                self.current = filter.metadata.xnslots as usize;
                self.run = self.current;
            }
        }
        !self.end(filter)
    }
}

pub struct Iter<'a> {
    filter: &'a QuotientFilter,
    cursor: Option<Qfi>,
}

impl Iterator for Iter<'_> {
    type Item = Entry;

    fn next(&mut self) -> Option<Self::Item> {
        let cursor = self.cursor.as_mut()?;
        let entry = cursor.entry(self.filter)?;
        if !cursor.advance(self.filter) {
            self.cursor = None;
        }
        Some(entry)
    }
}

impl std::iter::FusedIterator for Iter<'_> {}

impl QuotientFilter {
    pub(super) fn next_run(&self, position: usize) -> Option<usize> {
        let mut block = position / 64;
        let mut ignore = position % 64;
        while block < self.metadata.nblocks as usize {
            let occupied = self.occupieds(block) & !bitmask(ignore);
            let first = bitselect(occupied, 0);
            if first < 64 {
                let run = block * 64 + first;
                return (run < self.metadata.nslots as usize).then_some(run);
            }
            block += 1;
            ignore = 0;
        }
        None
    }

    pub fn iterator_at(&self, position: u64) -> Option<Qfi> {
        if position >= self.metadata.nslots {
            return None;
        }
        let run = self.next_run(position as usize)?;
        let cursor = Qfi {
            run,
            current: self.run_start(run).max(run),
        };
        (!cursor.end(self)).then_some(cursor)
    }

    /// Iterates without changing the filter counters. Use `iterator_at` and
    /// `Qfi::get` for the native counting cursor.
    pub fn iter(&self) -> Iter<'_> {
        Iter {
            filter: self,
            cursor: self.iterator_at(0),
        }
    }

    /// SPAdes merge adapter. Inserts in source order and returns immediately
    /// on capacity or count overflow, leaving prior insertions intact.
    pub fn merge_from(&mut self, source: &mut Self) -> bool {
        let Some(mut cursor) = source.iterator_at(0) else {
            return true;
        };
        loop {
            let Some(entry) = cursor.get(source) else {
                return true;
            };
            let existing = self.count_key_value(entry.key, entry.value);
            if existing.checked_add(entry.count).is_none()
                || !self.insert(entry.key, entry.value, entry.count)
            {
                return false;
            }
            if !cursor.advance(source) {
                return true;
            }
        }
    }

    /// Native two-way merge, with the right filter winning the first tie.
    pub fn merge(&mut self, left: &mut Self, right: &mut Self) {
        self.merge_ordered(&mut [left, right], true);
    }

    /// Merges filters in sorted key order, favoring the earliest source on
    /// ties. As with the native qf_multi_merge, capacity failures are ignored.
    pub fn multi_merge(&mut self, sources: &mut [&mut Self]) {
        self.merge_ordered(sources, false);
    }

    fn merge_ordered(&mut self, sources: &mut [&mut Self], reverse_ties: bool) {
        let mut cursors: Vec<_> = sources.iter().map(|source| source.iterator_at(0)).collect();
        let mut entries = BinaryHeap::new();
        let tie = |index| {
            if reverse_ties {
                usize::MAX - index
            } else {
                index
            }
        };
        for (index, (cursor, source)) in cursors.iter().zip(sources.iter_mut()).enumerate() {
            if let Some(entry) = cursor.as_ref().and_then(|cursor| cursor.get(source)) {
                entries.push(Reverse((entry.key, tie(index), index, entry)));
            }
        }
        while let Some(Reverse((_, _, index, entry))) = entries.pop() {
            let _ = self.insert(entry.key, entry.value, entry.count);
            let cursor = cursors[index].as_mut().expect("active merge cursor");
            let source = &mut sources[index];
            if cursor.advance(source) {
                if let Some(entry) = cursor.get(source) {
                    entries.push(Reverse((entry.key, tie(index), index, entry)));
                }
            }
        }
    }

    pub fn inner_product(&mut self, other: &mut Self) -> u64 {
        // Native qf_inner_product iterates the larger table (right on ties).
        let (scanned, lookup) = if self.metadata.size > other.metadata.size {
            (self, other)
        } else {
            (other, self)
        };
        let Some(mut cursor) = scanned.iterator_at(0) else {
            return 0;
        };
        let mut sum = 0u64;
        loop {
            let Some(entry) = cursor.get(scanned) else {
                return sum;
            };
            let count = lookup.count_key_value(entry.key, 0);
            sum = sum.wrapping_add(count.wrapping_mul(entry.count));
            if !cursor.advance(scanned) {
                return sum;
            }
        }
    }

    pub fn magnitude(&mut self) -> u64 {
        let Some(mut cursor) = self.iterator_at(0) else {
            return 0;
        };
        let mut sum = 0u64;
        loop {
            let Some(entry) = cursor.get(self) else {
                break;
            };
            sum = sum.wrapping_add(entry.count.wrapping_mul(entry.count));
            if !cursor.advance(self) {
                break;
            }
        }
        (sum as f64).sqrt() as u64
    }
}
