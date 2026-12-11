// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use super::kmer_helpers::{HKmerSet, fill_set};

pub fn print_usage() {
    eprintln!("usage: ./kmer_evaluator <reference.fasta> <contigs.fasta>");
}

pub fn run_comparison(reference_kmers: &HKmerSet, contig_kmers: &HKmerSet) {
    let total_genomic = reference_kmers.len();
    let total_contig = contig_kmers.len();
    let contig_genomic = reference_kmers.intersection(contig_kmers).count();
    let contig_non_genomic = total_contig - contig_genomic;
    let percentage = contig_genomic as f64 * 100.0 / total_genomic as f64;

    println!("Reference kmers:    {total_genomic}");
    println!("Contig kmers:       {total_contig}");
    println!("  Genomic:          {contig_genomic} ({percentage}%)");
    println!("  Non-genomic:      {contig_non_genomic}");
}

pub fn run(reference: &Path, contigs: &Path) -> io::Result<()> {
    let mut reference_kmers = HKmerSet::default();
    let mut contig_kmers = HKmerSet::default();
    println!("Filling set of reference kmers...");
    fill_set(&mut reference_kmers, reference)?;
    println!("Filling set of contig kmers...");
    fill_set(&mut contig_kmers, contigs)?;
    println!("Running comparison ");
    run_comparison(&reference_kmers, &contig_kmers);
    Ok(())
}
