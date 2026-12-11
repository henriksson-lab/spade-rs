// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{marker::PhantomData, ops::AddAssign, thread};

pub struct ParallelStatisticsCalcer<A> {
    num_threads: usize,
    _stat: PhantomData<fn() -> A>,
}

impl<A> ParallelStatisticsCalcer<A>
where
    A: Send + for<'a> AddAssign<&'a A>,
{
    pub fn new(num_threads: usize) -> Self {
        assert!(num_threads > 0);
        Self {
            num_threads,
            _stat: PhantomData,
        }
    }

    pub fn calculate(
        &self,
        n: usize,
        mut factory: impl FnMut() -> A,
        calculate_stat: impl Fn(&mut A, usize) + Sync,
    ) -> A {
        let mut stats: Vec<_> = (0..self.num_threads).map(|_| factory()).collect();
        let base_len = n / self.num_threads;
        let num_extra = n % self.num_threads;
        let calculate_stat = &calculate_stat;
        thread::scope(|scope| {
            let mut start = 0;
            for (worker, stat) in stats.iter_mut().enumerate() {
                let end = start + base_len + usize::from(worker < num_extra);
                if start != end {
                    scope.spawn(move || {
                        for i in start..end {
                            calculate_stat(stat, i);
                        }
                    });
                }
                start = end;
            }
        });

        let mut stats = stats.into_iter();
        let mut result = stats.next().expect("at least one statistics worker");
        for stat in stats {
            result += &stat;
        }
        result
    }
}

pub trait AddStatistic<T> {
    fn add(&mut self, stat: &T);
}

pub struct AdditiveStatisticsCalcer<'a, T, A> {
    stats: &'a [T],
    num_threads: usize,
    _stat: PhantomData<fn() -> A>,
}

impl<'a, T, A> AdditiveStatisticsCalcer<'a, T, A>
where
    T: Sync,
    A: Send + for<'b> AddAssign<&'b A> + AddStatistic<T>,
{
    pub fn new(stats: &'a [T], num_threads: usize) -> Self {
        Self {
            stats,
            num_threads,
            _stat: PhantomData,
        }
    }

    pub fn calculate(&self, factory: impl FnMut() -> A) -> A {
        ParallelStatisticsCalcer::new(self.num_threads).calculate(
            self.stats.len(),
            factory,
            |stat, i| stat.add(&self.stats[i]),
        )
    }
}
