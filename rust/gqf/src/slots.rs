use super::{BLOCK_HEADER, QuotientFilter, SLOTS_PER_BLOCK, bitmask};

// Same SWAR byte-prefix computation and select table as the pinned code.
const SELECT_IN_BYTE: [u8; 2048] = {
    const fn table() -> [u8; 2048] {
        let mut table = [8; 2048];
        let mut byte = 0;
        while byte < 256 {
            let mut rank = 0;
            let mut bit = 0;
            while bit < 8 {
                if byte & (1 << bit) != 0 {
                    table[rank * 256 + byte] = bit;
                    rank += 1;
                }
                bit += 1;
            }
            byte += 1;
        }
        table
    }
    table()
};

pub(super) fn bitrank(word: u64, position: usize) -> usize {
    (word & bitmask(position + 1)).count_ones() as usize
}

pub(super) fn bitselect(word: u64, rank: usize) -> usize {
    if rank >= word.count_ones() as usize {
        return 64;
    }
    const ONES_STEP_4: u64 = 0x1111_1111_1111_1111;
    const ONES_STEP_8: u64 = 0x0101_0101_0101_0101;
    const MSBS_STEP_8: u64 = 0x80 * ONES_STEP_8;
    let pairs = word - ((word & (0xa * ONES_STEP_4)) >> 1);
    let groups = (pairs & (3 * ONES_STEP_4)) + ((pairs >> 2) & (3 * ONES_STEP_4));
    let bytes = (groups + (groups >> 4)) & (0xf * ONES_STEP_8);
    let sums = bytes.wrapping_mul(ONES_STEP_8);
    let rank_bytes = (rank as u64) * ONES_STEP_8;
    let greater = (rank_bytes | MSBS_STEP_8).wrapping_sub(sums) & MSBS_STEP_8;
    let place = (greater.count_ones() * 8) as usize;
    let byte_rank = rank - ((((sums << 8) >> place) & 0xff) as usize);
    place + usize::from(SELECT_IN_BYTE[((word >> place) as usize & 0xff) | (byte_rank << 8)])
}

/// Shifts a span within one word, taking the carried low bits from the
/// preceding word. Bits outside the span are preserved.
pub fn shift_into_b2(previous: u64, current: u64, start: usize, end: usize, amount: usize) -> u64 {
    assert!(start <= end && end <= 64 && amount < 64);
    if amount == 0 || start == end {
        return current;
    }
    let mask = bitmask(end - start) << start;
    let carry = if start == 0 {
        previous >> (64 - amount)
    } else {
        0
    };
    ((carry | ((current & mask) << amount)) & mask) | (current & !mask)
}

impl QuotientFilter {
    fn block_start(&self, block: usize) -> usize {
        block * (BLOCK_HEADER + 8 * self.metadata.width())
    }

    fn read_word(&self, start: usize) -> u64 {
        self.blocks()
            .get(start..start + 8)
            .map_or(0, |bytes| u64::from_le_bytes(bytes.try_into().unwrap()))
    }

    fn write_word(&mut self, start: usize, word: u64) {
        self.blocks_mut()[start..start + 8].copy_from_slice(&word.to_le_bytes());
    }

    pub(super) fn occupieds(&self, block: usize) -> u64 {
        self.read_word(self.block_start(block) + 1)
    }

    fn runends(&self, block: usize) -> u64 {
        self.read_word(self.block_start(block) + 9)
    }

    fn set_runends(&mut self, block: usize, word: u64) {
        self.write_word(self.block_start(block) + 9, word);
    }

    pub(super) fn is_runend(&self, index: usize) -> bool {
        self.runends(index / SLOTS_PER_BLOCK) & (1 << (index % SLOTS_PER_BLOCK)) != 0
    }

    pub(super) fn is_occupied(&self, index: usize) -> bool {
        self.occupieds(index / SLOTS_PER_BLOCK) & (1 << (index % SLOTS_PER_BLOCK)) != 0
    }

    pub(super) fn set_runend(&mut self, index: usize, value: bool) {
        let block = index / SLOTS_PER_BLOCK;
        let mask = 1 << (index % SLOTS_PER_BLOCK);
        self.set_runends(
            block,
            (self.runends(block) & !mask) | (u64::from(value) * mask),
        );
    }

    pub(super) fn set_occupied(&mut self, index: usize, value: bool) {
        let block = index / SLOTS_PER_BLOCK;
        let mask = 1 << (index % SLOTS_PER_BLOCK);
        let word = (self.occupieds(block) & !mask) | (u64::from(value) * mask);
        self.write_word(self.block_start(block) + 1, word);
    }

    pub(super) fn get_slot(&self, index: usize) -> u64 {
        let width = self.metadata.width();
        let base = self.block_start(index / SLOTS_PER_BLOCK) + BLOCK_HEADER;
        let slot = index % SLOTS_PER_BLOCK;
        let blocks = self.blocks();
        // The standard CQF stores one byte per slot.
        if width == 8 {
            return u64::from(blocks.get(base + slot).copied().unwrap_or_default());
        }

        let position = slot * width;
        let start = base + position / 8;
        let shift = position % 8;
        let bytes = (width + shift).div_ceil(8);
        let value = match blocks.get(start..start + bytes) {
            Some(&[byte]) => u64::from(byte),
            Some(&[low, high]) => u64::from(u16::from_le_bytes([low, high])),
            Some(source) => {
                let mut value = [0; 8];
                value[..bytes].copy_from_slice(source);
                u64::from_le_bytes(value)
            }
            None => 0,
        };
        (value >> shift) & bitmask(width)
    }

    pub(super) fn set_slot(&mut self, index: usize, value: u64) {
        let width = self.metadata.width();
        let base = self.block_start(index / SLOTS_PER_BLOCK) + BLOCK_HEADER;
        let slot = index % SLOTS_PER_BLOCK;
        let blocks = self.blocks_mut();
        if width == 8 {
            blocks[base + slot] = value as u8;
            return;
        }

        let position = slot * width;
        let start = base + position / 8;
        let shift = position % 8;
        let bytes = (width + shift).div_ceil(8);
        let mask = bitmask(width) << shift;
        let shifted = (value << shift) & mask;
        let target = &mut blocks[start..start + bytes];
        match target {
            [byte] => *byte = (*byte & !(mask as u8)) | shifted as u8,
            [low, high] => {
                let current = u16::from_le_bytes([*low, *high]);
                [*low, *high] = ((current & !(mask as u16)) | shifted as u16).to_le_bytes();
            }
            _ => {
                let mut current = [0; 8];
                current[..bytes].copy_from_slice(target);
                let word = (u64::from_le_bytes(current) & !mask) | shifted;
                target.copy_from_slice(&word.to_le_bytes()[..bytes]);
            }
        }
    }

    fn raw_offset(&self, block: usize) -> usize {
        self.blocks()
            .get(self.block_start(block))
            .copied()
            .unwrap_or(0)
            .into()
    }

    pub(super) fn block_offset_add(&mut self, block: usize, delta: usize) {
        let index = self.block_start(block);
        let field = &mut self.blocks_mut()[index];
        *field = field.saturating_add(delta.min(u8::MAX.into()) as u8);
    }

    fn block_offset(&self, block: usize) -> usize {
        let offset = self.raw_offset(block);
        if offset < 255 {
            return offset;
        }
        // The native fallback walks predecessor blocks. Locate the first
        // unsaturated block iteratively so a long cluster cannot recurse.
        let mut first = block;
        while first > 0 && self.raw_offset(first) == 255 {
            first -= 1;
        }
        let mut offset = self.raw_offset(first);
        for previous in first..block {
            let previous_end = (previous + 1) * 64 - 1;
            offset = self.run_end_with_offset(previous_end, offset) - previous_end;
        }
        offset
    }

    pub(super) fn run_end(&self, bucket: usize) -> usize {
        self.run_end_with_offset(bucket, self.block_offset(bucket / 64))
    }

    fn run_end_with_offset(&self, bucket: usize, offset: usize) -> usize {
        let bucket_block = bucket / 64;
        let rank = bitrank(self.occupieds(bucket_block), bucket % 64);
        if rank == 0 {
            return (bucket_block * 64 + offset).saturating_sub(1).max(bucket);
        }
        let mut block = bucket_block + offset / 64;
        let mut ignore = offset % 64;
        let mut select_rank = rank - 1;
        while block < self.metadata.nblocks as usize {
            let ends = self.runends(block) & !bitmask(ignore);
            let position = bitselect(ends, select_rank);
            if position < 64 {
                return (block * 64 + position).max(bucket);
            }
            select_rank -= ends.count_ones() as usize;
            block += 1;
            ignore = 0;
        }
        self.metadata.xnslots as usize
    }

    fn offset_lower_bound(&self, slot: usize) -> i32 {
        let block = slot / 64;
        let position = slot % 64;
        let offset = self.raw_offset(block);
        let occupied = bitrank(self.occupieds(block), position);
        if offset <= position {
            let ends = ((self.runends(block) & bitmask(position)) >> offset).count_ones() as usize;
            occupied as i32 - ends as i32
        } else {
            (offset - position + occupied) as i32
        }
    }

    pub(super) fn is_empty_slot(&self, slot: usize) -> bool {
        self.offset_lower_bound(slot) == 0
    }

    pub(super) fn find_first_empty_slot(&self, mut slot: usize) -> usize {
        let end = self.metadata.xnslots as usize;
        while slot < end {
            let lower_bound = self.offset_lower_bound(slot);
            if lower_bound == 0 {
                return slot;
            }
            slot += lower_bound.max(1) as usize;
        }
        end
    }

    pub(super) fn next_runend(&self, position: usize) -> Option<usize> {
        let mut block = position / 64;
        let mut ignore = position % 64;
        while block < self.metadata.nblocks as usize {
            let bit = bitselect(self.runends(block) & !bitmask(ignore), 0);
            if bit < 64 {
                return Some(block * 64 + bit);
            }
            block += 1;
            ignore = 0;
        }
        None
    }

    pub(super) fn recompute_offsets(&mut self) {
        let mut next = self.next_run(0);
        let mut runend_position = 0;
        for block in 0..self.metadata.nblocks as usize {
            let boundary = block * 64;
            while let Some(bucket) = next.filter(|&bucket| bucket < boundary) {
                let Some(end) = self.next_runend(runend_position.max(bucket)) else {
                    return;
                };
                runend_position = end + 1;
                next = self.next_run(bucket + 1);
            }
            let start = self.block_start(block);
            self.blocks_mut()[start] = runend_position.saturating_sub(boundary).min(255) as u8;
        }
    }

    fn remainder_word_offset(&self, word: usize) -> usize {
        let width = self.metadata.width();
        self.block_start(word / width) + BLOCK_HEADER + 8 * (word % width)
    }

    pub(super) fn shift_remainders(&mut self, start_index: usize, empty_index: usize) {
        let width = self.metadata.width();
        let start = start_index * width;
        let end = (empty_index + 1) * width - 1;
        let first_word = start / 64;
        let final_word = end / 64;
        for word in (first_word..=final_word).rev() {
            let destination = self.remainder_word_offset(word);
            let first_bit = if word == first_word { start % 64 } else { 0 };
            let end_bit = if word == final_word { end % 64 + 1 } else { 64 };
            let previous = if word == first_word {
                0
            } else {
                self.read_word(self.remainder_word_offset(word - 1))
            };
            let value = shift_into_b2(
                previous,
                self.read_word(destination),
                first_bit,
                end_bit,
                width,
            );
            self.write_word(destination, value);
        }
    }

    pub(super) fn shift_slots(&mut self, first: usize, end: usize, distance: usize) {
        if first >= end {
            return;
        }
        if distance == 1 {
            self.shift_remainders(first, end);
        } else {
            for index in (first..end).rev() {
                self.set_slot(index + distance, self.get_slot(index));
            }
        }
    }

    pub(super) fn shift_runends(&mut self, first: usize, end: usize, distance: usize) {
        if first >= end {
            return;
        }
        if distance >= 64 {
            for index in (first..end).rev() {
                self.set_runend(index + distance, self.is_runend(index));
            }
            for index in first..first + distance {
                self.set_runend(index, false);
            }
            return;
        }
        let first_word = first / 64;
        let last = end + distance - 1;
        let last_word = last / 64;
        for word in (first_word..=last_word).rev() {
            let previous = if word == first_word {
                0
            } else {
                self.runends(word - 1)
            };
            let start_bit = if word == first_word { first % 64 } else { 0 };
            let end_bit = if word == last_word { last % 64 + 1 } else { 64 };
            let value = shift_into_b2(previous, self.runends(word), start_bit, end_bit, distance);
            self.set_runends(word, value);
        }
    }
}
