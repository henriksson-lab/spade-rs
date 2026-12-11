// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;

use crate::common::math::xmath::round_to_zero;

pub type HistType = BTreeMap<i32, usize>;

pub fn get_median(histogram: &HistType) -> f64 {
    let count = histogram.values().map(|&count| count as f64).sum::<f64>();
    let mut remaining = count;
    for (&size, &frequency) in histogram {
        remaining -= frequency as f64;
        if remaining <= count / 2.0 {
            return f64::from(size);
        }
    }
    panic!("cannot find a median in an empty insert-size histogram");
}

pub fn get_mad(histogram: &HistType, median: f64) -> f64 {
    let median = round_to_zero(median);
    let mut deviations = HistType::new();
    for (&size, &frequency) in histogram {
        // A later bin replaces an earlier bin at the same absolute deviation.
        deviations.insert(size.wrapping_sub(median).wrapping_abs(), frequency);
    }
    get_median(&deviations)
}

pub fn hist_crop(histogram: &HistType, low: f64, high: f64, output: &mut HistType) {
    for (&size, &frequency) in histogram {
        if f64::from(size) >= low && f64::from(size) <= high {
            output.entry(size).or_insert(frequency);
        }
    }
}

pub fn get_is_interval(quantile: f64, histogram: &HistType) -> (f64, f64) {
    let count = histogram.values().map(|&count| count as f64).sum::<f64>();
    let left = count * (1.0 - quantile) / 2.0;
    let right = count * (1.0 + quantile) / 2.0;

    let mut min_size = *histogram
        .first_key_value()
        .expect("insert-size histogram is empty")
        .0;
    let mut max_size = *histogram
        .last_key_value()
        .expect("insert-size histogram is empty")
        .0;
    let mut cumulative = 0.0;
    for (&size, &frequency) in histogram {
        if cumulative <= left {
            min_size = size;
        } else if cumulative <= right {
            max_size = size;
        }
        cumulative += frequency as f64;
    }
    (f64::from(min_size), f64::from(max_size))
}

pub fn find_median(histogram: &HistType, cropped: &mut HistType) -> (f64, f64) {
    let median = get_median(histogram);
    let mad = get_mad(histogram, median);
    let low = median - 5.0 * 1.4826 * mad;
    let high = median + 5.0 * 1.4826 * mad;
    hist_crop(histogram, low, high, cropped);
    let median = get_median(cropped);
    (median, get_mad(cropped, median))
}

pub fn find_mean(histogram: &HistType, percentiles: &mut BTreeMap<usize, usize>) -> (f64, f64) {
    let median = get_median(histogram);
    let mad = get_mad(histogram, median);
    let low = median - 5.0 * 1.4826 * mad;
    let high = median + 5.0 * 1.4826 * mad;
    let (mean, deviation, _) = truncated_mean(histogram, low, high);

    let low = mean - 5.0 * deviation;
    let high = mean + 5.0 * deviation;
    let (mean, deviation, count) = truncated_mean(histogram, low, high);

    let mut seen: usize = 0;
    for (&size, &frequency) in histogram {
        let value = f64::from(size);
        if value < low || value > high {
            continue;
        }
        let end = seen.wrapping_add(frequency);
        for quantile in (5..100).step_by(5) {
            let target = (quantile as f64 / 100.0 * count as f64) as usize;
            if seen < target && end >= target {
                percentiles.insert(quantile, size as usize);
            }
        }
        seen = end;
    }
    (mean, deviation)
}

fn truncated_mean(histogram: &HistType, low: f64, high: f64) -> (f64, f64, usize) {
    let mut count = 0usize;
    let mut sum = 0.;
    let mut squares = 0.;
    for (&size, &frequency) in histogram {
        let value = f64::from(size);
        if value < low || value > high {
            continue;
        }
        count = count.wrapping_add(frequency);
        sum += frequency as f64 * value;
        squares += frequency as f64 * value * value;
    }
    let mean = sum / count as f64;
    (mean, (squares / count as f64 - mean * mean).sqrt(), count)
}
