// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

pub fn ilog2(mut value: usize) -> usize {
    let mut power = 0;
    while value >= 256 {
        value >>= 8;
        power += 8;
    }
    value >>= 1;
    while value != 0 {
        power += 1;
        value >>= 1;
    }
    power
}

pub fn ilog2ceil(value: usize) -> usize {
    ilog2(value.wrapping_sub(1)) + 1
}

struct Run<I: Iterator> {
    first: Option<I::Item>,
    rest: I,
}

pub struct LoserTree<I: Iterator, C> {
    k: usize,
    entries: Vec<usize>,
    inner_cmp: C,
    runs: Vec<Option<Run<I>>>,
}

impl<I: Iterator, C: Fn(&I::Item, &I::Item) -> bool> LoserTree<I, C> {
    fn cmp(&self, left: usize, right: usize) -> bool {
        let Some(right) = self.runs[right].as_ref().and_then(|run| run.first.as_ref()) else {
            return true;
        };
        let Some(left) = self.runs[left].as_ref().and_then(|run| run.first.as_ref()) else {
            return false;
        };
        (self.inner_cmp)(left, right)
    }

    fn init_winner(&mut self, root: usize) -> usize {
        if root >= self.k {
            return root - self.k;
        }

        let left = self.init_winner(2 * root);
        let right = self.init_winner(2 * root + 1);
        if self.cmp(left, right) {
            self.entries[root] = right;
            left
        } else {
            self.entries[root] = left;
            right
        }
    }

    pub fn new(runs: impl IntoIterator<Item = I>, inner_cmp: C) -> Self {
        let mut runs: Vec<_> = runs
            .into_iter()
            .map(|mut rest| {
                let first = rest.next();
                Some(Run { first, rest })
            })
            .collect();
        let k = 1 << ilog2ceil(runs.len().max(1));
        let mut entries = vec![0; 2 * k];
        for i in 0..k {
            entries[k + i] = i;
        }
        runs.resize_with(k, || None);

        let mut tree = Self {
            k,
            entries,
            inner_cmp,
            runs,
        };
        tree.entries[0] = tree.init_winner(1);
        tree
    }

    fn replay_from(&mut self, mut winner: usize) -> (Option<I::Item>, usize) {
        let Some(run) = &mut self.runs[winner] else {
            return (None, winner);
        };
        let Some(value) = run.first.take() else {
            return (None, winner);
        };
        run.first = run.rest.next();
        let mut node = (winner + self.k) >> 1;
        while node > 0 {
            if self.cmp(self.entries[node], winner) {
                std::mem::swap(&mut self.entries[node], &mut winner);
            }
            node >>= 1;
        }
        (Some(value), winner)
    }

    pub fn empty(&self) -> bool {
        self.top().is_none()
    }

    pub fn multi_merge_unique(
        &mut self,
        output: &mut impl Extend<I::Item>,
        amount: usize,
    ) -> usize {
        if amount == 0 {
            return 0;
        }

        let Some(mut previous) = self.pop() else {
            return 0;
        };
        let mut count = 0;
        loop {
            let Some(winner) = self.top() else {
                output.extend(std::iter::once(previous));
                count += 1;
                break;
            };
            if !(self.inner_cmp)(&previous, winner) {
                self.replay();
                continue;
            }

            output.extend(std::iter::once(previous));
            count += 1;
            if count == amount {
                break;
            }
            previous = self.pop().expect("loser tree winner is present");
        }
        count
    }

    pub fn multi_merge(&mut self, output: &mut impl Extend<I::Item>, amount: usize) -> usize {
        let mut count = 0;
        while count < amount {
            let Some(winner) = self.pop() else {
                break;
            };
            output.extend(std::iter::once(winner));
            count += 1;
        }
        count
    }

    pub fn pop(&mut self) -> Option<I::Item> {
        let (value, winner) = self.replay_from(self.entries[0]);
        self.entries[0] = winner;
        value
    }

    pub fn top(&self) -> Option<&I::Item> {
        self.runs[self.entries[0]].as_ref()?.first.as_ref()
    }

    pub fn replay(&mut self) {
        self.entries[0] = self.replay_from(self.entries[0]).1;
    }
}

pub type Less<T> = fn(&T, &T) -> bool;

pub fn make_loser_tree<I: Iterator>(
    runs: impl IntoIterator<Item = I>,
) -> LoserTree<I, Less<I::Item>>
where
    I::Item: PartialOrd,
{
    LoserTree::new(runs, PartialOrd::lt)
}

pub fn make_loser_tree_by<I, C>(runs: impl IntoIterator<Item = I>, cmp: C) -> LoserTree<I, C>
where
    I: Iterator,
    C: Fn(&I::Item, &I::Item) -> bool,
{
    LoserTree::new(runs, cmp)
}
