use super::counter::COUNTER_SLOTS;
use super::{QuotientFilter, SLOTS_PER_BLOCK, bitmask};

enum Operation {
    Empty,
    Append,
    Insert,
}

impl QuotientFilter {
    pub(super) fn key_parts(&self, key: u64) -> Option<(usize, u64)> {
        let width = self.metadata.width();
        let bucket = key >> width;
        (bucket < self.metadata.nslots).then(|| (bucket as usize, key & bitmask(width)))
    }

    pub(super) fn run_start(&self, bucket: usize) -> usize {
        if bucket == 0 {
            0
        } else {
            self.run_end(bucket - 1) + 1
        }
    }

    fn set_first(&mut self, bucket: usize, remainder: u64) {
        self.set_runend(bucket, true);
        self.set_slot(bucket, remainder);
        self.set_occupied(bucket, true);
        self.metadata.ndistinct_elts += 1;
        self.metadata.noccupied_slots += 1;
        self.metadata.nelts = self.metadata.nelts.wrapping_add(1);
    }

    /// Increment the counter for a prehashed key. The pinned GQF ignores
    /// the value argument.
    pub fn insert(&mut self, key: u64, _value: u64, count: u64) -> bool {
        if self.full() {
            return false;
        }
        let Some((bucket, remainder)) = self.key_parts(key) else {
            return false;
        };
        let success = match count {
            0 => true,
            1 => self.insert_one(bucket, remainder),
            _ => self.insert_many(bucket, remainder, count),
        };
        self.update_mapped_metadata();
        success
    }

    /// Increment by one below the given cap. As in the pinned implementation,
    /// the load-limit check precedes the count check.
    pub fn insert_capped(&mut self, key: u64, cap: u64) -> bool {
        if self.full() {
            return false;
        }
        let Some((bucket, remainder)) = self.key_parts(key) else {
            return false;
        };
        if self.count_key_value(key, 0) >= cap {
            return true;
        }
        let success = self.insert_one(bucket, remainder);
        self.update_mapped_metadata();
        success
    }

    fn insert_one(&mut self, bucket: usize, remainder: u64) -> bool {
        if self.is_empty_slot(bucket) {
            self.set_first(bucket, remainder);
            return true;
        }

        let run_end = self.run_end(bucket);
        let empty_slot = self.find_first_empty_slot(run_end + 1);
        if empty_slot >= self.metadata.xnslots as usize {
            return false;
        }
        let mut operation = Some(Operation::Empty);
        let mut insert_index = run_end + 1;
        let mut new_value = remainder;
        let mut run_start = self.run_start(bucket);

        if self.is_occupied(bucket) {
            let mut current = self.get_slot(run_start);
            let mut zero_terminator = run_start;
            if current == 0 {
                let mut this = run_start + 1;
                while this < run_end && self.get_slot(this) != 0 {
                    this += 1;
                }
                if this < run_end && self.get_slot(this + 1) == 0 {
                    zero_terminator = this + 1;
                } else if run_start < run_end && self.get_slot(run_start + 1) == 0 {
                    zero_terminator = run_start + 1;
                }
                if remainder != 0 {
                    run_start = zero_terminator + 1;
                    current = self.get_slot(run_start);
                }
            }

            while current < remainder && run_start <= run_end {
                if run_start < run_end && self.get_slot(run_start + 1) < current {
                    run_start += 2;
                    while run_start < run_end && self.get_slot(run_start) != current {
                        run_start += 1;
                    }
                }
                run_start += 1;
                current = self.get_slot(run_start);
            }

            if run_start > run_end {
                operation = Some(Operation::Append);
                insert_index = run_start;
                self.metadata.ndistinct_elts += 1;
            } else if current != remainder {
                operation = Some(Operation::Insert);
                insert_index = run_start;
                self.metadata.ndistinct_elts += 1;
            } else if run_start == run_end
                || (remainder > 0 && self.get_slot(run_start + 1) > remainder)
                || (remainder == 0 && zero_terminator == run_start)
            {
                operation = Some(Operation::Insert);
                insert_index = run_start;
            } else if (remainder > 0 && self.get_slot(run_start + 1) == remainder)
                || (remainder == 0 && zero_terminator == run_start + 1)
            {
                operation = Some(Operation::Insert);
                insert_index = run_start + 1;
                new_value = 0;
            } else if remainder == 0 && zero_terminator == run_start + 2 {
                operation = Some(Operation::Insert);
                insert_index = run_start + 1;
                new_value = 1;
            } else {
                insert_index = run_start + 1;
                while insert_index < run_end && self.get_slot(insert_index + 1) != remainder {
                    insert_index += 1;
                }
                if insert_index == run_end {
                    return false;
                }

                let mask = bitmask(self.metadata.width());
                let (digit, carry) = loop {
                    let mut digit = self.get_slot(insert_index);
                    if digit == 0 {
                        digit = 1 + u64::from(current == 1);
                    }
                    digit = (digit + 1) & mask;
                    let mut carry = digit == 0;
                    if digit == 0 {
                        digit = 1;
                    }
                    if digit == current {
                        digit = (digit + 1) & mask;
                    }
                    if digit == 0 {
                        digit = 1;
                        carry = true;
                    }
                    self.set_slot(insert_index, digit);
                    insert_index -= 1;
                    if insert_index == run_start || !carry {
                        break (digit, carry);
                    }
                };

                if insert_index == run_start && (carry || (current != 0 && digit >= current)) {
                    operation = Some(Operation::Insert);
                    insert_index = run_start + 1;
                    new_value = if carry { 2 } else { 0 };
                } else {
                    operation = None;
                }
            }
        }

        if let Some(operation) = operation {
            self.shift_remainders(insert_index, empty_slot);
            self.set_slot(insert_index, new_value);
            self.shift_runends(insert_index, empty_slot, 1);
            self.update_runends(operation, insert_index, insert_index);
            for block in bucket / SLOTS_PER_BLOCK + 1..=empty_slot / SLOTS_PER_BLOCK {
                self.block_offset_add(block, 1);
            }
            self.metadata.noccupied_slots += 1;
        }
        self.metadata.nelts = self.metadata.nelts.wrapping_add(1);
        self.set_occupied(bucket, true);
        true
    }

    fn insert_many(&mut self, bucket: usize, remainder: u64, count: u64) -> bool {
        let run_end = self.run_end(bucket);
        if !self.is_occupied(bucket) && !self.is_runend(bucket) && run_end == bucket {
            self.set_first(bucket, remainder);
            return count == 1 || self.insert_many(bucket, remainder, count - 1);
        }

        let mut slots = [0; COUNTER_SLOTS];
        let mut run_start = self.run_start(bucket);
        let mut distinct = true;
        let (operation, remainders, overwrites) = if !self.is_occupied(bucket) {
            (
                Operation::Empty,
                self.encode_counter(remainder, count, &mut slots),
                0,
            )
        } else {
            let (mut current, mut current_count, mut current_end) = self.decode_counter(run_start);
            while current < remainder && !self.is_runend(current_end) {
                if current_end + 1 >= self.metadata.xnslots as usize {
                    return false;
                }
                run_start = current_end + 1;
                (current, current_count, current_end) = self.decode_counter(run_start);
            }
            if current < remainder {
                run_start = current_end + 1;
                (
                    Operation::Append,
                    self.encode_counter(remainder, count, &mut slots),
                    0,
                )
            } else if current == remainder {
                let Some(total) = current_count.checked_add(count) else {
                    return false;
                };
                distinct = false;
                let operation = if self.is_runend(current_end) {
                    Operation::Append
                } else {
                    Operation::Insert
                };
                (
                    operation,
                    self.encode_counter(remainder, total, &mut slots),
                    current_end - run_start + 1,
                )
            } else {
                (
                    Operation::Insert,
                    self.encode_counter(remainder, count, &mut slots),
                    0,
                )
            }
        };

        if !self.insert_replace_slots(operation, bucket, run_start, remainders, overwrites) {
            return false;
        }
        if distinct {
            self.metadata.ndistinct_elts += 1;
        }
        self.set_occupied(bucket, true);
        // Native modify_metadata accepts an int even when inserting a u64 count.
        self.metadata.nelts = self
            .metadata
            .nelts
            .wrapping_add_signed(i64::from(count as i32));
        true
    }

    fn insert_replace_slots(
        &mut self,
        operation: Operation,
        bucket: usize,
        overwrite_index: usize,
        remainders: &[u64],
        overwrites: usize,
    ) -> bool {
        let Some(insertions) = remainders.len().checked_sub(overwrites) else {
            return false;
        };
        let start = overwrite_index + overwrites;
        if insertions > 0 {
            let mut empties = [0; COUNTER_SLOTS];
            let empties = &mut empties[..insertions];
            let mut next = start;
            for empty in empties.iter_mut().rev() {
                *empty = self.find_first_empty_slot(next);
                if *empty >= self.metadata.xnslots as usize {
                    return false;
                }
                next = *empty + 1;
            }

            for (index, pair) in empties.windows(2).enumerate() {
                self.shift_slots(pair[1] + 1, pair[0], index + 1);
            }
            self.shift_slots(start, empties[insertions - 1], insertions);
            for (index, pair) in empties.windows(2).enumerate() {
                self.shift_runends(pair[1] + 1, pair[0], index + 1);
            }
            self.shift_runends(start, empties[insertions - 1], insertions);

            let last = overwrite_index + remainders.len() - 1;
            for slot in start..last {
                self.set_runend(slot, false);
            }
            self.update_runends(operation, start, last);

            for block in bucket / 64 + 1..=empties[insertions - 1] / 64 {
                self.block_offset_add(block, insertions);
            }
            for (index, pair) in empties.windows(2).rev().enumerate() {
                for block in pair[1] / 64 + 1..=pair[0] / 64 {
                    self.block_offset_add(block, insertions - index - 1);
                }
            }
        }
        for (index, &remainder) in remainders.iter().enumerate() {
            self.set_slot(overwrite_index + index, remainder);
        }
        self.metadata.noccupied_slots += insertions as u64;
        true
    }

    fn update_runends(&mut self, operation: Operation, append_at: usize, end: usize) {
        match operation {
            Operation::Empty => self.set_runend(end, true),
            Operation::Append => {
                self.set_runend(append_at - 1, false);
                self.set_runend(end, true);
            }
            Operation::Insert => self.set_runend(end, false),
        }
    }

    pub fn count_key_value(&self, key: u64, _value: u64) -> u64 {
        let Some((bucket, remainder)) = self.key_parts(key) else {
            return 0;
        };
        if !self.is_occupied(bucket) {
            return 0;
        }
        let mut start = self.run_start(bucket).max(bucket);
        while start < self.metadata.xnslots as usize {
            let (current, count, end) = self.decode_counter(start);
            if current == remainder {
                return count;
            }
            if self.is_runend(end) {
                break;
            }
            start = end + 1;
        }
        0
    }

    /// Code in the pinned C implementation ignores values and only stores one
    /// association per prehashed key.
    pub fn query(&self, key: u64) -> Option<(u64, u64)> {
        let count = self.count_key_value(key, 0);
        (count != 0).then_some((0, count))
    }

    pub fn count_key(&self, key: u64) -> u64 {
        self.count_key_value(key, 0)
    }
}
