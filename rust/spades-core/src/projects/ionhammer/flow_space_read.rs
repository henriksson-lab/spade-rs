// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::VecDeque;
use std::ops::{Index, IndexMut};

use super::h_seq::{HomopolymerRun, to_homopolymer_runs};
use crate::common::io::reads::single_read::SingleRead;

pub struct FlowSpaceRead {
    name: Vec<u8>,
    runs: VecDeque<HomopolymerRun>,
}

impl FlowSpaceRead {
    pub fn new(read: &SingleRead) -> Self {
        let mut runs = VecDeque::new();
        to_homopolymer_runs(read.get_sequence_string(), &mut runs);
        Self {
            name: read.name().to_vec(),
            runs,
        }
    }

    pub fn from_runs(runs: impl IntoIterator<Item = HomopolymerRun>) -> Self {
        Self {
            name: Vec::new(),
            runs: runs.into_iter().collect(),
        }
    }

    pub fn size(&self) -> usize {
        self.runs.len()
    }

    pub fn name(&self) -> &[u8] {
        &self.name
    }

    pub fn trim_left(&mut self, n_runs: usize) {
        self.runs.drain(..n_runs.min(self.runs.len()));
    }

    pub fn trim_right(&mut self, n_runs: usize) {
        self.runs.truncate(self.runs.len().saturating_sub(n_runs));
    }

    pub fn get_sequence_string(&self) -> String {
        self.runs.iter().map(|run| run.str()).collect()
    }

    pub fn data(&self) -> &VecDeque<HomopolymerRun> {
        &self.runs
    }
}

impl Index<usize> for FlowSpaceRead {
    type Output = HomopolymerRun;

    fn index(&self, index: usize) -> &Self::Output {
        &self.runs[index]
    }
}

impl IndexMut<usize> for FlowSpaceRead {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.runs[index]
    }
}
