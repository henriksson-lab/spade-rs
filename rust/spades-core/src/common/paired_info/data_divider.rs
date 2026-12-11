// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::ops::Range;

use crate::common::math::xmath::gr;

use super::index_point::{DeDistance, PairInfo, Point, rounded_d};

pub struct DataDivider {
    threshold: usize,
    points: Vec<Point>,
}

impl DataDivider {
    pub fn new(threshold: usize, points: Vec<Point>) -> Self {
        Self { threshold, points }
    }

    pub fn divide_data(&self) -> Vec<Range<usize>> {
        assert!(!self.points.is_empty(), "cannot divide an empty histogram");
        let mut intervals = Vec::new();
        let mut begin = 0;
        for i in 0..self.points.len() - 1 {
            if self.is_a_new_cluster(i) {
                intervals.push(begin..i + 1);
                begin = i + 1;
            }
        }
        intervals.push(begin..self.points.len());
        intervals
    }

    pub fn divide_and_smooth_data<E: Copy>(
        &self,
        (first, second): (E, E),
        new_data: &mut Vec<PairInfo<E>>,
        weight: impl Fn(i32) -> f64,
    ) -> Vec<Range<usize>> {
        let intervals = self.divide_data();
        let mut result = Vec::with_capacity(intervals.len());
        for interval in intervals {
            let low = rounded_d(&self.points[interval.start]);
            let high = rounded_d(&self.points[interval.end - 1]);
            assert!(low <= high, "histogram points must be sorted by distance");
            let begin = new_data.len();
            for distance in low..=high {
                let mut value = 0.0;
                for point in &self.points[interval.clone()] {
                    value +=
                        f64::from(point.weight) * weight(distance.wrapping_sub(rounded_d(point)));
                }
                new_data.push(PairInfo::from_distance(
                    first,
                    second,
                    distance.into(),
                    value.into(),
                    DeDistance::default(),
                ));
            }
            result.push(begin..new_data.len());
        }
        result
    }

    fn is_a_new_cluster(&self, index: usize) -> bool {
        let distance = f32::from(self.points[index].d);
        let next = f32::from(self.points[index + 1].d);
        gr((next - distance).abs(), self.threshold as f32)
    }
}
