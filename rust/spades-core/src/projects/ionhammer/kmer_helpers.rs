// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashSet;
use std::io;
use std::path::Path;
use std::sync::Mutex;

use xxhash_rust::xxh3::Xxh3DefaultBuilder;

use crate::common::io::reads::{
    file_reader::FileReadStream, read_processor::ReadProcessor, single_read::SingleRead,
};

use super::hkmer::{HKmer, K};
use super::kmer_data::ion_read_flags;
use super::valid_hkmer_generator::ValidHKmerGenerator;

pub type HKmerSet = HashSet<HKmer, Xxh3DefaultBuilder>;

struct SetFiller<'a> {
    kmers: Mutex<&'a mut HKmerSet>,
}

impl<'a> SetFiller<'a> {
    fn new(kmers: &'a mut HKmerSet) -> Self {
        Self {
            kmers: Mutex::new(kmers),
        }
    }

    fn process_string(&self, sequence: &[u8]) {
        if sequence.is_empty() {
            return;
        }
        let mut kmers = Vec::with_capacity(sequence.len());
        let mut generator = ValidHKmerGenerator::<K>::new(
            sequence,
            None,
            ValidHKmerGenerator::<K>::DEFAULT_BAD_QUALITY_THRESHOLD,
        );
        while generator.has_more() {
            kmers.push(*generator.kmer());
            kmers.push(!*generator.kmer());
            generator.next();
        }
        self.push_kmers(kmers);
    }

    fn push_kmers(&self, kmers: Vec<HKmer>) {
        self.kmers
            .lock()
            .expect("IonHammer k-mer set")
            .extend(kmers);
    }

    fn process(&self, read: SingleRead) -> bool {
        self.process_string(read.get_sequence_string());
        false
    }
}

pub fn fill_set(kmers: &mut HKmerSet, filename: &Path) -> io::Result<()> {
    let num_threads = 16;
    let filler = SetFiller::new(kmers);
    let mut reader = FileReadStream::new(filename, ion_read_flags())?;
    ReadProcessor::new(num_threads).run(&mut reader, |read| filler.process(read))?;
    Ok(())
}
