// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

pub struct QualityProbabilities {
    quality_probs: [f64; 256],
    quality_lprobs: [f64; 256],
    quality_rprobs: [f64; 256],
    quality_lrprobs: [f64; 256],
}

impl QualityProbabilities {
    pub fn new() -> Self {
        let quality_rprobs = std::array::from_fn(|quality| {
            if quality < 3 {
                0.75
            } else {
                10.0_f64.powf(-(quality as f64) / 10.0)
            }
        });
        let quality_probs = quality_rprobs.map(|error| 1.0 - error);
        Self {
            quality_probs,
            quality_lprobs: quality_probs.map(f64::ln),
            quality_rprobs,
            quality_lrprobs: quality_rprobs.map(f64::ln),
        }
    }

    pub fn get_prob(&self, quality: u8, log: bool) -> f64 {
        let index = usize::from(quality);
        if log {
            self.quality_lprobs[index]
        } else {
            self.quality_probs[index]
        }
    }

    pub fn get_rev_prob(&self, quality: u8, log: bool) -> f64 {
        let index = usize::from(quality);
        if log {
            self.quality_lrprobs[index]
        } else {
            self.quality_rprobs[index]
        }
    }
}

impl Default for QualityProbabilities {
    fn default() -> Self {
        Self::new()
    }
}
