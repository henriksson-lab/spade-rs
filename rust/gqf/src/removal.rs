use super::QuotientFilter;
use super::counter::COUNTER_SLOTS;

// The pinned header declares removal and replacement. Its C file contains
// only an unused, incomplete shifting helper. These implement the declared
// operations using the same ordered runs and packed counter representation.
impl QuotientFilter {
    pub fn remove(&mut self, key: u64, _value: u64, count: u64) {
        let Some((bucket, remainder)) = self.key_parts(key) else {
            return;
        };
        if count == 0 || !self.is_occupied(bucket) {
            return;
        }
        let start = self.run_start(bucket).max(bucket);
        let end = self.run_end(bucket);
        let mut position = start;
        while position <= end && position < self.metadata.xnslots as usize {
            let (current, current_count, counter_end) = self.decode_counter(position);
            if current > remainder {
                return;
            }
            if current == remainder {
                let remaining = current_count.saturating_sub(count);
                let mut encoded = [0; COUNTER_SLOTS];
                let encoded = self.encode_counter(remainder, remaining, &mut encoded);
                let Some(removed_slots) = (counter_end - position + 1).checked_sub(encoded.len())
                else {
                    return;
                };
                for (offset, &slot) in encoded.iter().enumerate() {
                    self.set_slot(position + offset, slot);
                }
                if removed_slots != 0 {
                    self.remove_counter_slots(bucket, start, end, counter_end, removed_slots);
                }
                if remaining == 0 {
                    self.metadata.ndistinct_elts = self.metadata.ndistinct_elts.wrapping_sub(1);
                }
                self.metadata.noccupied_slots -= removed_slots as u64;
                self.metadata.nelts = self.metadata.nelts.wrapping_sub(current_count - remaining);
                self.update_mapped_metadata();
                return;
            }
            position = counter_end + 1;
        }
    }

    fn remove_counter_slots(
        &mut self,
        bucket: usize,
        start: usize,
        end: usize,
        counter_end: usize,
        count: usize,
    ) {
        for source in counter_end + 1..=end {
            self.set_slot(source - count, self.get_slot(source));
        }
        self.clear_slots(end + 1 - count, end);
        let mut next_position = end + 1 - count;
        if next_position == start {
            self.set_occupied(bucket, false);
        } else {
            self.set_runend(next_position - 1, true);
        }

        let mut previous_end = end;
        let mut next_bucket = self.next_run(bucket + 1);
        while let Some(home) = next_bucket {
            let old_start = home.max(previous_end + 1);
            let new_start = home.max(next_position);
            if new_start == old_start {
                break;
            }
            let Some(old_end) = self.next_runend(old_start) else {
                break;
            };
            for (offset, source) in (old_start..=old_end).enumerate() {
                self.set_slot(new_start + offset, self.get_slot(source));
            }
            next_position = new_start + old_end - old_start + 1;
            self.clear_slots(next_position, old_end);
            self.set_runend(next_position - 1, true);
            previous_end = old_end;
            next_bucket = self.next_run(home + 1);
        }
        self.recompute_offsets();
    }

    fn clear_slots(&mut self, start: usize, end: usize) {
        for slot in start..=end {
            self.set_slot(slot, 0);
            self.set_runend(slot, false);
        }
    }

    pub fn delete_key_value(&mut self, key: u64, value: u64) {
        self.remove(key, value, u64::MAX);
    }

    pub fn delete_key(&mut self, key: u64) {
        self.delete_key_value(key, 0);
    }

    /// The pinned implementation does not store individual values. Replacing
    /// the associated value therefore leaves the key and its count unchanged.
    pub fn replace(&mut self, _key: u64, _old_value: u64, _new_value: u64) {}
}
