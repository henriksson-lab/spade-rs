// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::assembly_graph::paths::mapping_path::MappingRange;
use crate::common::math::xmath::le;

use super::insert_size_refiner::HistType;
use super::paired_info_buffer::EdgePair;

pub fn paired_read_count_weight(_: &EdgePair, _: &MappingRange, _: &MappingRange) -> f64 {
    1.0
}

pub fn kmer_count_product_weight(_: &EdgePair, first: &MappingRange, second: &MappingRange) -> f64 {
    first
        .initial_range
        .size()
        .wrapping_mul(second.initial_range.size()) as f64
}

pub struct WeightDeWrapper {
    new_hist: Vec<f64>,
    left_x: i32,
    insert_size: i32,
}

impl WeightDeWrapper {
    pub fn new(histogram: &HistType, insert_size: f64) -> Self {
        let mut result = Self {
            new_hist: Vec::new(),
            left_x: 0,
            insert_size: insert_size as i32,
        };
        result.extend_linear(histogram);
        result
    }

    fn extend_linear(&mut self, histogram: &HistType) {
        let sum_weight = histogram
            .values()
            .fold(0usize, |sum, &value| sum.wrapping_add(value));
        let mut entries = histogram.iter();
        let (&first_size, &first_weight) = entries.next().expect("insert-size histogram is empty");
        self.left_x = first_size;
        self.new_hist.push(first_weight as f64 / sum_weight as f64);
        let mut previous_size = first_size;
        let mut previous_weight = first_weight;
        for (&size, &weight) in entries {
            let slope = (weight as f64 - previous_weight as f64) / (size - previous_size) as f64;
            for step in previous_size + 1..=size {
                self.new_hist.push(
                    (previous_weight as f64 + slope * (step - previous_size) as f64)
                        / sum_weight as f64,
                );
            }
            previous_size = size;
            previous_weight = weight;
        }
    }

    pub fn count_weight(&self, x: i32) -> f64 {
        let index = i64::from(self.insert_size) - i64::from(self.left_x) + i64::from(x) - 1;
        let Some(&weight) = usize::try_from(index)
            .ok()
            .and_then(|index| self.new_hist.get(index))
        else {
            return 0.0;
        };
        assert!(le(weight, 1.0));
        1000.0 * weight
    }
}

pub fn unity_function(_: i32) -> f64 {
    1.0
}
