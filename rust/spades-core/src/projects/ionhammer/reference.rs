// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::io;
use std::path::{Path, PathBuf};

use super::hkmer::HKmer;
use super::kmer_helpers::{HKmerSet, fill_set};

pub struct GenomReferenceOracle {
    pub file_path: PathBuf,
    reference_kmers: HKmerSet,
}

impl GenomReferenceOracle {
    pub fn new(file_path: &Path) -> io::Result<Self> {
        let mut reference_kmers = HKmerSet::default();
        fill_set(&mut reference_kmers, file_path)?;
        eprintln!("Reference kmers:    {}", reference_kmers.len());
        Ok(Self {
            file_path: file_path.to_path_buf(),
            reference_kmers,
        })
    }

    pub fn is_genomic(&self, kmer: &HKmer) -> bool {
        self.reference_kmers.contains(kmer)
    }

    pub fn kmer_set_stats(&self, kmers: &HKmerSet, set_name: &str) {
        eprintln!("Stats for {set_name}");

        let total_genomic = self.reference_kmers.len();
        let total_set = kmers.len();
        let set_genomic = self
            .reference_kmers
            .iter()
            .filter(|&kmer| kmers.contains(kmer))
            .count();
        let set_non_genomic = total_set - set_genomic;
        let percentage = set_genomic as f64 * 100.0 / total_genomic as f64;

        eprintln!("Set kmers:       {total_set}");
        eprintln!("Genomic: {set_genomic} ({percentage}%)");
        eprintln!("NonGenomic: {set_non_genomic}");
    }
}
