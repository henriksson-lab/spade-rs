// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use crate::common::hmm::hmmfile::{Hmm, amino_frequencies, open_file_for_pathracer};

pub const MM: usize = 0;
pub const MI: usize = 1;
pub const MD: usize = 2;
pub const IM: usize = 3;
pub const II: usize = 4;
pub const DM: usize = 5;
pub const DD: usize = 6;
pub const NUM_TRANSITIONS: usize = 7;

#[derive(Clone, Debug)]
pub struct DigitalCoding {
    inmap: [u8; 128],
}

impl DigitalCoding {
    pub fn from_hmm(hmm: &Hmm) -> Self {
        let mut inmap = *hmm.alphabet_input_map();
        if hmm.alphabet_size() == 20 {
            // PathRacer uses the same stop marker as the assembly graph translator.
            inmap[usize::from(b'X')] = 20;
        }
        Self { inmap }
    }

    pub fn encode(&self, letter: u8) -> usize {
        self.inmap
            .get(usize::from(letter))
            .copied()
            .map_or(usize::MAX, usize::from)
    }
}

impl Default for DigitalCoding {
    fn default() -> Self {
        let mut inmap = [0; 128];
        for (i, &letter) in b"ACGT".iter().enumerate() {
            inmap[usize::from(letter)] = i as u8;
        }
        Self { inmap }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct StateLimits {
    pub l25: usize,
    pub l100: usize,
    pub l500: usize,
}

impl Default for StateLimits {
    fn default() -> Self {
        Self {
            l25: 1_000_000,
            l100: 50_000,
            l500: 10_000,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Fees {
    pub m: usize,
    pub k: usize,
    pub t: Vec<[f64; NUM_TRANSITIONS]>,
    pub mat: Vec<Vec<f64>>,
    pub ins: Vec<Vec<f64>>,
    pub code: DigitalCoding,
    pub consensus: Vec<u8>,
    pub name: String,
    pub state_limits: StateLimits,
    pub max_insertion_length: usize,
    pub absolute_threshold: f64,
    pub frame_shift_cost: f64,
    pub cleavage_cost: f64,
    pub local: bool,
    pub minimal_match_length: usize,
    pub use_experimental_i_loop_processing: bool,
}

impl Default for Fees {
    fn default() -> Self {
        Self {
            m: 0,
            k: 4,
            t: Vec::new(),
            mat: Vec::new(),
            ins: Vec::new(),
            code: DigitalCoding::default(),
            consensus: Vec::new(),
            name: String::new(),
            state_limits: StateLimits::default(),
            max_insertion_length: 30,
            absolute_threshold: 250.0,
            frame_shift_cost: 0.0,
            cleavage_cost: 0.0,
            local: false,
            minimal_match_length: 50,
            use_experimental_i_loop_processing: false,
        }
    }
}

impl Fees {
    pub fn empty_sequence_score(&self) -> f64 {
        let mut cost = self.t[0][MD];
        for i in 1..self.m {
            cost += self.t[i][DD];
        }
        cost += self.t[self.m][DM];
        -cost
    }

    pub fn all_matches_score_for(&self, sequence: &[u8]) -> f64 {
        assert_eq!(sequence.len(), self.m);
        let mut cost = 0.0;
        for i in 0..=self.m {
            cost += self.t[i][MM];
        }
        for (i, &letter) in sequence.iter().enumerate() {
            cost += self.mat[i + 1]
                .get(self.code.encode(letter))
                .copied()
                .unwrap_or(f64::INFINITY);
        }
        -cost
    }

    pub fn all_matches_score(&self) -> f64 {
        self.all_matches_score_for(&self.consensus)
    }

    pub fn is_proteomic(&self) -> bool {
        self.k == 20
    }

    pub fn is_nucleotide(&self) -> bool {
        !self.is_proteomic()
    }

    pub fn check_i_loop(&self, i: usize) -> bool {
        self.t[i][II] + self.minimum_insertion(i) > 0.0
    }

    pub fn count_negative_loops(&self) -> usize {
        (0..=self.m).filter(|&i| !self.check_i_loop(i)).count()
    }

    pub fn is_i_loop_non_negative(&self, i: usize) -> bool {
        self.check_i_loop(i)
    }

    pub fn check_i_negative_loops(&self) -> bool {
        for i in 0..=self.m {
            if !self.check_i_loop(i) {
                path_log!("{} {i} {}", self.t[i][II], self.minimum_insertion(i));
                path_log!("{}", self.t[i][II]);
                return false;
            }
        }
        true
    }

    fn minimum_insertion(&self, node: usize) -> f64 {
        self.ins[node]
            .iter()
            .copied()
            .reduce(|minimum, value| if value < minimum { value } else { minimum })
            .expect("an emission per alphabet symbol")
    }

    pub fn reverse(&mut self) {
        self.consensus.reverse();
        self.ins.reverse();
        self.mat[1..].reverse();

        for i in 0..self.m.div_ceil(2) {
            let other = self.m - i;
            let (left, right) = self.t.split_at_mut(other);
            for transition in [II, MM, DD] {
                std::mem::swap(&mut left[i][transition], &mut right[0][transition]);
            }
        }
        for i in 0..=self.m {
            let other = self.m - i;
            let md = self.t[i][MD];
            self.t[i][MD] = self.t[other][DM];
            self.t[other][DM] = md;

            let im = self.t[i][IM];
            self.t[i][IM] = self.t[other][MI];
            self.t[other][MI] = im;
        }

        self.t[0][DM] = 0.0;
        self.t[0][DD] = f64::INFINITY;
        self.t[self.m][MD] = f64::INFINITY;
        self.t[self.m][DD] = f64::INFINITY;
    }

    pub fn reversed(&self) -> Self {
        let mut copy = self.clone();
        copy.reverse();
        copy
    }
}

pub fn levenshtein_fees(sequence: &[u8], mismatch: f64, gap_open: f64, gap_ext: f64) -> Fees {
    let m = sequence.len();
    let mut fees = Fees {
        m,
        consensus: sequence.to_ascii_uppercase(),
        t: vec![[0.0; NUM_TRANSITIONS]; m + 1],
        mat: vec![vec![mismatch; 4]; m + 1],
        ins: vec![vec![0.0; 4]; m + 1],
        ..Fees::default()
    };

    let inf = f64::INFINITY;
    fees.mat[0].fill(inf);
    for (i, &letter) in sequence.iter().enumerate() {
        let code = fees.code.encode(letter);
        if let Some(value) = fees.mat[i + 1].get_mut(code) {
            *value = 0.0;
        }
    }

    for t in &mut fees.t {
        t[IM] = 0.0;
        t[II] = gap_ext;
        t[MI] = gap_open;
    }

    fees.t[0][MD] = gap_open;
    fees.t[0][DD] = inf;
    fees.t[0][DM] = inf;
    for i in 1..m {
        fees.t[i][MD] = gap_open;
        fees.t[i][DD] = gap_ext;
        fees.t[i][DM] = 0.0;
    }
    fees.t[m][MD] = inf;
    fees.t[m][DD] = inf;
    fees.t[m][DM] = 0.0;

    for t in &mut fees.t {
        t[MM] = 0.0;
    }
    fees
}

pub fn fees_from_hmm(hmm: &Hmm, lambda: f64) -> io::Result<Fees> {
    let m = hmm.length();
    let k = hmm.alphabet_size();
    let prior = match k {
        4 => vec![0.25; 4],
        20 => amino_frequencies().to_vec(),
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unsupported PathRacer HMM alphabet",
            ));
        }
    };
    let consensus = hmm
        .consensus()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "HMM has no consensus"))?
        .to_bytes()
        .to_ascii_uppercase();
    let all_k = if k == 4 { 4 } else { 21 };
    let mut fees = Fees {
        m,
        k,
        name: hmm.name().to_string_lossy().into_owned(),
        consensus,
        code: DigitalCoding::from_hmm(hmm),
        t: Vec::with_capacity(m + 1),
        mat: Vec::with_capacity(m + 1),
        ins: Vec::with_capacity(m + 1),
        ..Fees::default()
    };

    for i in 0..=m {
        fees.t
            .push(hmm.transitions(i).map(|p| f64::from(-p.log2())));
        let mut mat = Vec::with_capacity(all_k);
        let mut ins = Vec::with_capacity(all_k);
        let matches = hmm.match_emissions(i);
        let insertions = hmm.insert_emissions(i);
        for j in 0..k {
            let prior_log = prior[j].log2();
            mat.push(f64::from(-matches[j].log2() + prior_log) + lambda);
            ins.push(f64::from(-insertions[j].log2() + prior_log) + lambda);
        }
        if all_k == 21 {
            mat.push(f64::INFINITY);
            ins.push(f64::INFINITY);
        }
        fees.mat.push(mat);
        fees.ins.push(ins);
    }
    Ok(fees)
}

pub fn fees_from_file(filename: &Path) -> io::Result<Fees> {
    let hmm = open_file_for_pathracer(filename)?
        .read()?
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "HMM file contains no models"))?;
    fees_from_hmm(&hmm, 0.0)
}
