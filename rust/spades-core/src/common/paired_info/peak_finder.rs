// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::ops::{Add, Mul, Sub};

use crate::common::math::xmath::{gr, le, ls};

use super::index_point::PairInfo;

#[derive(Clone, Copy, Debug, Default)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl From<f64> for Complex {
    fn from(re: f64) -> Self {
        Self { re, im: 0.0 }
    }
}

impl Add for Complex {
    type Output = Self;

    fn add(self, right: Self) -> Self {
        Self {
            re: self.re + right.re,
            im: self.im + right.im,
        }
    }
}

impl Sub for Complex {
    type Output = Self;

    fn sub(self, right: Self) -> Self {
        Self {
            re: self.re - right.re,
            im: self.im - right.im,
        }
    }
}

impl Mul for Complex {
    type Output = Self;

    fn mul(self, right: Self) -> Self {
        Self {
            re: self.re * right.re - self.im * right.im,
            im: self.re * right.im + self.im * right.re,
        }
    }
}

pub type PeakHist = Vec<(i32, f64)>;

pub struct PeakFinder {
    delta: usize,
    percentage: f64,
    weight: f64,
    y: Vec<f64>,
    x_left: i32,
    x_right: i32,
    data_len: usize,
    hist: Vec<Complex>,
}

impl PeakFinder {
    pub fn new<E>(
        data: &[PairInfo<E>],
        begin: usize,
        end: usize,
        _range: usize,
        delta: usize,
        percentage: f64,
        _derivative_threshold: f64,
    ) -> Self {
        let (x, y): (Vec<_>, Vec<_>) = data[begin..end]
            .iter()
            .map(|pair| (pair.rounded_d(), pair.weight()))
            .unzip();
        let x_left = *x.first().expect("peak finder requires at least one pair");
        let x_right = x
            .last()
            .unwrap()
            .checked_add(1)
            .expect("peak histogram right bound");
        let data_len = (i64::from(x_right) - i64::from(x_left)) as usize;
        let (hist, weight) = extend_linear(&x, &y, data_len, x_left, x_right);
        Self {
            delta,
            percentage,
            weight,
            y,
            x_left,
            x_right,
            data_len,
            hist,
        }
    }

    pub fn weight(&self) -> f64 {
        self.weight
    }

    pub fn get_normalized_weight(&self) -> f64 {
        self.weight
    }

    pub fn get_in(&self) -> &[Complex] {
        &self.hist
    }

    pub fn get_out(&self) -> &[Complex] {
        &self.hist
    }

    pub fn fft_smoothing(&mut self, cutoff: f64) {
        if self.data_len == 1 {
            self.hist[0] = self.y[0].into();
            return;
        }

        let baseline = self.init_baseline();
        for (i, bin) in self.hist[..self.data_len].iter_mut().enumerate() {
            bin.re -= baseline[i];
        }
        fft(&mut self.hist, false);
        let critical = cutoff as usize;
        let denominator = critical.wrapping_mul(critical) as f64;
        for (i, bin) in self.hist[..self.data_len.min(critical)]
            .iter_mut()
            .enumerate()
        {
            let scale = 1.0 - (i as f64 * i as f64) / denominator;
            bin.re *= scale;
            bin.im *= scale;
        }
        if critical < self.hist.len() {
            self.hist[critical..].fill(Complex::default());
        }
        fft(&mut self.hist, true);
        for (i, bin) in self.hist[..self.data_len].iter_mut().enumerate() {
            bin.re += baseline[i];
        }
    }

    fn init_baseline(&self) -> Vec<f64> {
        let count = ((self.data_len as f64 * self.percentage) as usize).max(1);
        assert!(
            count <= self.data_len,
            "peak finder baseline exceeds histogram length"
        );
        let mut mean_begin = 0.0;
        let mut mean_end = 0.0;
        for i in 0..count {
            mean_begin += self.hist[i].re;
            mean_end += self.hist[self.data_len - i - 1].re;
        }
        let count = count as f64;
        let y1 = mean_begin / count;
        let y2 = mean_end / count;
        let x1 = count / 2.0;
        let x2 = self.data_len as f64 - count / 2.0;
        (0..self.data_len)
            .map(|i| y1 + (y2 - y1) * (i as f64 - x1) / (x2 - x1))
            .collect()
    }

    pub fn is_peak_at_range(&self, distance: i32, _range: usize) -> bool {
        self.is_local_maximum(distance, self.x_left, self.x_right, self.delta)
    }

    pub fn is_peak(&self, distance: i32) -> bool {
        self.is_peak_at_range(distance, 10)
    }

    pub fn list_peaks(&self) -> PeakHist {
        let mut peaks = BTreeMap::new();
        let mut iteration = 0;
        for mut index in self.x_left..self.x_right {
            while index < self.x_right - 1 && index > self.x_left && iteration < 5 {
                let right = self.right_derivative(index);
                let left = self.left_derivative(index);
                if gr(right, 0.0) && gr(right, -left) {
                    index += 1;
                    if iteration & 1 == 0 {
                        iteration += 1;
                    }
                } else if le(left, 0.0) {
                    index -= 1;
                    if iteration & 1 == 1 {
                        iteration += 1;
                    }
                } else {
                    break;
                }
            }

            if index < 0 || !self.is_peak_at_range(index, 5) {
                continue;
            }

            let left = self.x_left.max(index.saturating_sub(20));
            let right = self.x_right.min(index.saturating_add(21));
            let mut weight = 0.0;
            for i in left..right {
                weight += self.height(i);
            }
            peaks.entry(index).or_insert(100.0 * weight);
        }
        peaks.into_iter().collect()
    }

    fn height(&self, distance: i32) -> f64 {
        assert!((self.x_left..self.x_right).contains(&distance));
        self.hist[(i64::from(distance) - i64::from(self.x_left)) as usize].re
    }

    fn left_derivative(&self, distance: i32) -> f64 {
        assert!(distance > self.x_left);
        self.height(distance) - self.height(distance - 1)
    }

    fn right_derivative(&self, distance: i32) -> f64 {
        assert!(distance < self.x_right - 1);
        self.height(distance + 1) - self.height(distance)
    }

    fn middle_derivative(&self, distance: i32) -> f64 {
        assert!(distance > self.x_left && distance < self.x_right - 1);
        0.5 * (self.height(distance + 1) - self.height(distance - 1))
    }

    pub fn derivative(&self, distance: i32) -> f64 {
        if distance == self.x_right - 1 {
            self.left_derivative(distance)
        } else if distance == self.x_left {
            self.right_derivative(distance)
        } else {
            self.middle_derivative(distance)
        }
    }

    fn is_local_maximum(&self, peak: i32, left: i32, right: i32, delta: usize) -> bool {
        let mut index_max = peak;
        for index in left..right {
            if ls(self.height(index_max), self.height(index)) {
                index_max = index;
            }
        }
        index_max.abs_diff(peak) as usize <= delta
    }
}

fn extend_linear(
    x: &[i32],
    y: &[f64],
    data_len: usize,
    x_left: i32,
    x_right: i32,
) -> (Vec<Complex>, f64) {
    let mut hist = Vec::with_capacity(data_len);
    let mut weight = 0.0;
    let mut next = 1;
    for position in x_left..x_right {
        let bin = if next == x.len() {
            f64::from(x_right)
        } else {
            let left = x[next - 1];
            let right = x[next];
            assert!(left < right, "peak histogram distances must be distinct");
            (f64::from(position - left) * y[next] + y[next - 1] * f64::from(right - position))
                / f64::from(right - left)
        };
        hist.push(bin.into());
        weight += bin;

        if next < x.len() && position == x[next] {
            next += 1;
        }
    }
    (hist, weight)
}

fn reverse_bits(mut value: usize, width: u32) -> usize {
    let mut reversed = 0;
    for _ in 0..width {
        reversed = (reversed << 1) | (value & 1);
        value >>= 1;
    }
    reversed
}

fn fft(values: &mut Vec<Complex>, inverse: bool) {
    let n = values.len().next_power_of_two();
    let width = n.trailing_zeros();
    values.resize(n, Complex::default());
    for i in 0..n {
        let reversed = reverse_bits(i, width);
        if i < reversed {
            values.swap(i, reversed);
        }
    }

    let mut len = 2;
    while len <= n {
        let angle = 2.0 * PI / len as f64 * if inverse { -1.0 } else { 1.0 };
        let step = Complex {
            re: angle.cos(),
            im: angle.sin(),
        };
        for chunk in values.chunks_exact_mut(len) {
            let (left, right) = chunk.split_at_mut(len / 2);
            let mut weight = Complex::from(1.0);
            for (lower, upper) in left.iter_mut().zip(right) {
                let a = *lower;
                let b = *upper * weight;
                *lower = a + b;
                *upper = a - b;
                weight = weight * step;
            }
        }
        len *= 2;
    }

    if inverse {
        for value in values {
            value.re /= n as f64;
            value.im /= n as f64;
        }
    }
}
