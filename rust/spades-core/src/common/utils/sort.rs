// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

/// Reproduces the pinned libstdc++ `std::sort` permutation for callers that
/// use the resulting order to pick candidates or assign numeric sequence IDs.
pub(crate) fn libstdcxx_sort_by<T>(values: &mut [T], before: impl Fn(&T, &T) -> bool) {
    const INSERTION_LIMIT: usize = 16;

    fn partition_ranges<T>(mut values: &mut [T], before: &impl Fn(&T, &T) -> bool, mut depth: u32) {
        while values.len() > INSERTION_LIMIT {
            if depth == 0 {
                heap_sort(values, before);
                return;
            }
            depth -= 1;

            let middle = values.len() / 2;
            let last = values.len() - 1;
            let (a, b, c) = (&values[1], &values[middle], &values[last]);
            // Select the median of these positions with the native comparator's tie order.
            let pivot = if before(a, b) {
                if before(b, c) {
                    middle
                } else if before(a, c) {
                    last
                } else {
                    1
                }
            } else if before(a, c) {
                1
            } else if before(b, c) {
                last
            } else {
                middle
            };
            values.swap(0, pivot);

            let mut left = 1;
            let mut right = values.len();
            loop {
                while before(&values[left], &values[0]) {
                    left += 1;
                }
                right -= 1;
                while before(&values[0], &values[right]) {
                    right -= 1;
                }
                if left >= right {
                    break;
                }
                values.swap(left, right);
                left += 1;
            }

            let (prefix, suffix) = values.split_at_mut(left);
            partition_ranges(suffix, before, depth);
            values = prefix;
        }
    }

    // Move the preferred child up, choosing the right child on ties, then
    // move the displaced entry back toward the root as far as necessary.
    fn settle_heap<T>(heap: &mut [T], root: usize, before: &impl Fn(&T, &T) -> bool) {
        let mut hole = root;
        while hole < heap.len() / 2 {
            let left = hole * 2 + 1;
            let right = left + 1;
            let child = if right < heap.len() && !before(&heap[right], &heap[left]) {
                right
            } else {
                left
            };
            heap.swap(hole, child);
            hole = child;
        }
        while hole > root {
            let parent = (hole - 1) / 2;
            if !before(&heap[parent], &heap[hole]) {
                break;
            }
            heap.swap(hole, parent);
            hole = parent;
        }
    }

    fn heap_sort<T>(values: &mut [T], before: &impl Fn(&T, &T) -> bool) {
        for root in (0..values.len() / 2).rev() {
            settle_heap(values, root, before);
        }
        for end in (1..values.len()).rev() {
            values.swap(0, end);
            settle_heap(&mut values[..end], 0, before);
        }
    }

    if values.len() > INSERTION_LIMIT {
        partition_ranges(values, &before, 2 * values.len().ilog2());
    }
    for index in 1..values.len() {
        let mut position = index;
        while position != 0 && before(&values[index], &values[position - 1]) {
            position -= 1;
        }
        values[position..=index].rotate_right(1);
    }
}
