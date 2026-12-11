// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

pub struct SimpleTwoClassClustering {
    samples: Vec<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BestSplit {
    pub score: f64,
    pub split: f64,
    pub left_sum: f64,
    pub left_weight: f64,
    pub right_sum: f64,
    pub right_weight: f64,
}

impl SimpleTwoClassClustering {
    pub fn new(max_size: usize) -> Self {
        Self {
            samples: Vec::with_capacity(max_size),
        }
    }

    pub fn add(&mut self, sample: f64) {
        self.samples.push(sample);
    }

    fn score(sum: f64, weight: f64) -> f64 {
        if weight > 3.0 {
            -sum * sum * (1.0 + 2.0 * (weight + 1.0).ln()) / weight
        } else {
            0.0
        }
    }

    pub fn find_best_split(&mut self) -> f64 {
        self.samples.sort_unstable_by(f64::total_cmp);
        Self::simple_threshold_estimation(&self.samples).split
    }

    pub fn estimate_alpha(&mut self) -> f64 {
        let split = self.find_best_split();
        0.5_f64.ln() / split
    }

    pub fn simple_threshold_estimation(sorted_samples: &[f64]) -> BestSplit {
        let total_sum: f64 = sorted_samples.iter().sum();
        let total_weight = sorted_samples.len() as f64;

        let mut best = BestSplit::default();
        let mut sum = 0.0;
        for (index, &sample) in sorted_samples.iter().enumerate() {
            sum += sample;
            let weight = (index + 1) as f64;
            let split_score =
                Self::score(sum, weight) + Self::score(total_sum - sum, total_weight - weight);
            if split_score <= best.score {
                best.score = split_score;
                best.left_weight = weight;
                best.left_sum = sum;
                best.split = sample;
            }
        }
        best.right_sum = total_sum - best.left_sum;
        best.right_weight = total_weight - best.left_weight;
        best
    }
}

impl Default for SimpleTwoClassClustering {
    fn default() -> Self {
        Self::new(100)
    }
}
