// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use super::nucl::is_nucl;
use super::sequence::Sequence;

#[derive(Clone)]
pub struct Chromosome {
    pub name: Vec<u8>,
    pub sequence: Vec<u8>,
}

impl Chromosome {
    pub fn new(chr_name: &[u8], seq: &[u8]) -> Self {
        Self {
            name: chr_name.to_vec(),
            sequence: seq.to_vec(),
        }
    }
}

#[derive(Default)]
pub struct GenomeStorage {
    glued_genome: Vec<u8>,
    full_genome: Vec<Chromosome>,
}

impl GenomeStorage {
    fn acgtise(&self, s: &[u8]) -> Vec<u8> {
        let mut tmp = s.to_vec();
        tmp.make_ascii_uppercase();
        tmp.retain(|&c| is_nucl(c));
        tmp
    }

    /// Matches C++ `GenomeStorage(const std::string&)`.
    pub fn from_string(s: &[u8]) -> Self {
        let mut result = Self {
            glued_genome: s.to_vec(),
            full_genome: Vec::new(),
        };
        let fixed = result.acgtise(&result.glued_genome);
        result.full_genome.push(Chromosome::new(b"genome", &fixed));
        result
    }

    /// Matches C++ `GenomeStorage(const std::vector<Chromosome>&)`.
    pub fn from_chromosomes(chromosomes: &[Chromosome]) -> Self {
        let mut result = Self {
            glued_genome: Vec::new(),
            full_genome: chromosomes.to_vec(),
        };
        for chromosome in chromosomes {
            let fixed = result.acgtise(&chromosome.sequence);
            result.glued_genome.extend_from_slice(&fixed);
        }
        result
    }

    /// Matches C++ `GenomeStorage(const std::vector<std::string>&)`.
    pub fn from_chromosome_sequences(chromosomes: &[impl AsRef<[u8]>]) -> Self {
        let mut result = Self::default();
        for (index, sequence) in chromosomes.iter().enumerate() {
            let fixed = result.acgtise(sequence.as_ref());
            let name = format!("chr{}", index + 1);
            result
                .full_genome
                .push(Chromosome::new(name.as_bytes(), &fixed));
            result.glued_genome.extend_from_slice(&fixed);
        }
        result
    }

    pub fn get_sequence(&self) -> Sequence {
        let mut sequence = Vec::new();
        let mut l = 0;
        let mut r = 0;
        for (i, &c) in self.glued_genome.iter().enumerate() {
            if !is_nucl(c) {
                if r > l {
                    sequence.extend_from_slice(&self.glued_genome[l..r]);
                }
                r = i + 1;
                l = i + 1;
            } else {
                r += 1;
            }
        }
        if r > l {
            sequence.extend_from_slice(&self.glued_genome[l..r]);
        }
        Sequence::from_sequence(sequence.as_slice(), false)
    }

    pub fn get_chromosomes(&self) -> Vec<Chromosome> {
        self.full_genome.clone()
    }

    pub fn set_sequence(&mut self, s: &Sequence) {
        self.glued_genome = s.str().into_bytes();
    }

    pub fn str(&self) -> Vec<u8> {
        self.glued_genome.clone()
    }

    pub fn size(&self) -> usize {
        self.glued_genome.len()
    }
}
