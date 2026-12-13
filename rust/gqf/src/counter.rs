use super::{QuotientFilter, bitmask};

pub(super) const COUNTER_SLOTS: usize = 67;

impl QuotientFilter {
    pub(super) fn encode_counter<'a>(
        &self,
        remainder: u64,
        mut count: u64,
        slots: &'a mut [u64; COUNTER_SLOTS],
    ) -> &'a [u64] {
        let mut start = slots.len();
        let mut push = |value| {
            start -= 1;
            slots[start] = value;
        };
        match count {
            0 => {}
            1 => push(remainder),
            2 => {
                push(remainder);
                push(remainder);
            }
            3 => {
                push(remainder);
                push(0);
                push(remainder);
            }
            _ => {
                push(remainder);
                let mut base = bitmask(self.metadata.width());
                if remainder == 0 {
                    push(0);
                    count -= 4;
                } else {
                    base -= 1;
                    count -= 3;
                }
                let leading = loop {
                    let mut digit = count % base + 1;
                    if remainder != 0 && digit >= remainder {
                        digit += 1;
                    }
                    push(digit);
                    count /= base;
                    if count == 0 {
                        break digit;
                    }
                };
                if remainder != 0 && leading >= remainder {
                    push(0);
                }
                push(remainder);
            }
        }
        &slots[start..]
    }

    /// Returns the remainder, multiplicity, and inclusive end of the counter.
    pub(super) fn decode_counter(&self, index: usize) -> (u64, u64, usize) {
        let remainder = self.get_slot(index);
        if self.is_runend(index) {
            return (remainder, 1, index);
        }
        let mut digit = self.get_slot(index + 1);
        if self.is_runend(index + 1) || (remainder > 0 && digit >= remainder) {
            let repeated = usize::from(digit == remainder);
            return (remainder, 1 + repeated as u64, index + repeated);
        }
        if remainder > 0 && digit == 0 && self.get_slot(index + 2) == remainder {
            return (remainder, 3, index + 2);
        }
        if remainder == 0 && digit == 0 {
            return if self.get_slot(index + 2) == 0 {
                (0, 3, index + 2)
            } else {
                (0, 2, index + 1)
            };
        }

        let mut count = 0u64;
        let base = bitmask(self.metadata.width()) - u64::from(remainder != 0);
        let mut end = index + 1;
        while digit != remainder && end < self.metadata.xnslots as usize && !self.is_runend(end) {
            if digit > remainder {
                digit -= 1;
            }
            if digit != 0 && remainder != 0 {
                digit -= 1;
            }
            count = count.wrapping_mul(base).wrapping_add(digit);
            end += 1;
            digit = self.get_slot(end);
        }
        if remainder != 0 {
            return (remainder, count.wrapping_add(3), end);
        }
        if self.is_runend(end) || self.get_slot(end + 1) != 0 {
            return (0, 1, index);
        }
        (0, count.wrapping_add(4), end + 1)
    }
}
