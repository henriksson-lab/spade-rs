// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.
// Original header created by vyahhi on 03.03.2011.

pub struct Quality {
    qual: Vec<u8>,
}

impl Quality {
    pub fn new(s: &[u8]) -> Self {
        Self { qual: s.to_vec() }
    }

    /// Matches C++ `Quality::operator[](size_t) const`.
    pub fn get(&self, i: usize) -> i32 {
        i32::from(self.qual[i] as i8)
    }

    pub fn str(&self) -> Vec<u8> {
        self.qual.clone()
    }
}
