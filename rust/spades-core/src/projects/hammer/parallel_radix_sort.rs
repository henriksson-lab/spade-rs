//***************************************************************************
//* Copyright (c) 2023-2024 SPAdes team
//* Copyright (c) 2015-2022 Saint Petersburg State University
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

// Copyright 2010, Takuya Akiba
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
// notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
// copyright notice, this list of conditions and the following disclaimer
// in the documentation and/or other materials provided with the
// distribution.
//     * Neither the name of Takuya Akiba nor the names of its
// contributors may be used to endorse or promote products derived from
// this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

use std::thread;

const DEFAULT_RADIX_BITS: usize = 8;

pub trait RadixKey: Copy + Send + Sync {
    const BITS: usize;

    fn digit(&self, shift: usize, radix_bits: usize) -> usize;
}

macro_rules! unsigned_keys {
    ($($key:ty),* $(,)?) => {$(
        impl RadixKey for $key {
            const BITS: usize = <$key>::BITS as usize;

            fn digit(&self, shift: usize, radix_bits: usize) -> usize {
                ((*self >> shift) as usize) & ((1 << radix_bits) - 1)
            }
        }
    )*};
}

macro_rules! signed_keys {
    ($(($key:ty, $unsigned:ty)),* $(,)?) => {$(
        impl RadixKey for $key {
            const BITS: usize = <$key>::BITS as usize;

            fn digit(&self, shift: usize, radix_bits: usize) -> usize {
                let key = (*self as $unsigned) ^ (1 << (<$key>::BITS - 1));
                key.digit(shift, radix_bits)
            }
        }
    )*};
}

macro_rules! decimal_keys {
    ($(($key:ty, $unsigned:ty)),* $(,)?) => {$(
        impl RadixKey for $key {
            const BITS: usize = <$unsigned>::BITS as usize;

            fn digit(&self, shift: usize, radix_bits: usize) -> usize {
                let key = self.to_bits();
                let sign = key >> (<$unsigned>::BITS - 1);
                let mask = sign.wrapping_neg() | (1 << (<$unsigned>::BITS - 1));
                (key ^ mask).digit(shift, radix_bits)
            }
        }
    )*};
}

unsigned_keys!(u8, u16, u32, u64, u128, usize);
signed_keys!(
    (i8, u8),
    (i16, u16),
    (i32, u32),
    (i64, u64),
    (i128, u128),
    (isize, usize)
);
decimal_keys!((f32, u32), (f64, u64));

/// Stable least-significant-digit sorting, with contiguous ranges processed in
/// input order within each destination bucket.
fn sort_internal<T: Copy + Send + Sync>(
    data: &mut [T],
    scratch: &mut Vec<T>,
    bits: usize,
    radix_bits: usize,
    threads: usize,
    extract: impl Fn(&T, usize, usize) -> usize + Sync,
) {
    if data.len() < 2 {
        return;
    }
    assert!(radix_bits > 0 && radix_bits < usize::BITS as usize);
    scratch.resize(data.len(), data[0]);
    let threads = threads.max(1).min(data.len());
    let chunk_size = data.len().div_ceil(threads);
    let mut from = &mut *data;
    let mut to = scratch.as_mut_slice();

    for shift in (0..bits).step_by(radix_bits) {
        let digit = |key: &T| extract(key, shift, radix_bits);
        if threads == 1 {
            let counts = histogram(from, 1 << radix_bits, &digit);
            let ranges = scatter_ranges(to, &[counts])
                .pop()
                .expect("single worker output");
            scatter(from, ranges, &digit);
        } else {
            thread::scope(|scope| {
                let jobs: Vec<_> = from
                    .chunks(chunk_size)
                    .map(|chunk| {
                        let digit = &digit;
                        scope.spawn(move || histogram(chunk, 1 << radix_bits, digit))
                    })
                    .collect();
                let counts: Vec<_> = jobs
                    .into_iter()
                    .map(|job| job.join().expect("radix histogram worker panicked"))
                    .collect();
                let ranges = scatter_ranges(to, &counts);
                for (chunk, output) in from.chunks(chunk_size).zip(ranges) {
                    let digit = &digit;
                    scope.spawn(move || scatter(chunk, output, digit));
                }
            });
        }
        std::mem::swap(&mut from, &mut to);
    }
    if bits.div_ceil(radix_bits) % 2 != 0 {
        to.copy_from_slice(from);
    }
}

fn histogram<T>(source: &[T], buckets: usize, digit: &impl Fn(&T) -> usize) -> Vec<usize> {
    let mut counts = vec![0; buckets];
    for key in source {
        counts[digit(key)] += 1;
    }
    counts
}

fn scatter_ranges<'a, T>(mut output: &'a mut [T], counts: &[Vec<usize>]) -> Vec<Vec<&'a mut [T]>> {
    let buckets = counts[0].len();
    let mut ranges: Vec<_> = counts.iter().map(|_| Vec::with_capacity(buckets)).collect();
    for bucket in 0..buckets {
        for (worker, counts) in ranges.iter_mut().zip(counts) {
            let (range, remaining) = output.split_at_mut(counts[bucket]);
            worker.push(range);
            output = remaining;
        }
    }
    ranges
}

fn scatter<T: Copy>(source: &[T], mut output: Vec<&mut [T]>, digit: &impl Fn(&T) -> usize) {
    let mut cursors = vec![0; output.len()];
    for key in source {
        let bucket = digit(key);
        output[bucket][cursors[bucket]] = *key;
        cursors[bucket] += 1;
    }
}

pub struct KeySort<T> {
    scratch: Vec<T>,
}

impl<T: RadixKey> KeySort<T> {
    pub fn new(max_elements: usize) -> Self {
        Self {
            scratch: Vec::with_capacity(max_elements),
        }
    }

    pub fn sort(&mut self, data: &mut [T], threads: usize) {
        sort_internal(
            data,
            &mut self.scratch,
            T::BITS,
            DEFAULT_RADIX_BITS,
            threads,
            T::digit,
        );
    }
}

pub struct PairSort<K, V> {
    pairs: Vec<(K, V)>,
    scratch: Vec<(K, V)>,
}

impl<K: Copy + Send + Sync, V: Copy + Send + Sync> PairSort<K, V> {
    pub fn new(max_elements: usize) -> Self {
        Self {
            pairs: Vec::with_capacity(max_elements),
            scratch: Vec::with_capacity(max_elements),
        }
    }

    pub fn sort_with(
        &mut self,
        keys: &mut [K],
        values: &mut [V],
        bits: usize,
        radix_bits: usize,
        threads: usize,
        extract: impl Fn(&K, usize, usize) -> usize + Sync,
    ) {
        assert_eq!(keys.len(), values.len());
        self.pairs.clear();
        self.pairs
            .extend(keys.iter().copied().zip(values.iter().copied()));
        sort_internal(
            &mut self.pairs,
            &mut self.scratch,
            bits,
            radix_bits,
            threads,
            |(key, _), shift, radix| extract(key, shift, radix),
        );
        for ((key, value), &(sorted_key, sorted_value)) in
            keys.iter_mut().zip(values).zip(&self.pairs)
        {
            *key = sorted_key;
            *value = sorted_value;
        }
    }
}

impl<K: RadixKey, V: Copy + Send + Sync> PairSort<K, V> {
    pub fn sort(&mut self, keys: &mut [K], values: &mut [V], threads: usize) {
        self.sort_with(keys, values, K::BITS, DEFAULT_RADIX_BITS, threads, K::digit);
    }
}

pub fn sort_keys<T: RadixKey>(data: &mut [T], threads: usize) {
    KeySort::new(data.len()).sort(data, threads);
}

pub fn sort_pairs<K: RadixKey, V: Copy + Send + Sync>(
    keys: &mut [K],
    values: &mut [V],
    threads: usize,
) {
    PairSort::new(keys.len()).sort(keys, values, threads);
}
