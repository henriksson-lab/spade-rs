// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, sync::Arc};

use crate::common::{
    kmer_index::kmer_counting::{
        CqfKmerFilter, KmerCountingRead, KmerProcessor, KmerSequenceProcessor, RollingKmerHasher,
    },
    sequence::{rtseq::RtSeq, sequence::Sequence},
};

use super::{
    filtering_reader_wrapper::{filtering_wrap, filtering_wrap_list},
    paired_read::UniversalPairedRead,
    read_stream::ReadStream,
    read_stream_vector::ReadStreamList,
    single_read::{SingleRead, SingleReadSeq},
};

struct KmerMultiplicityFiller<'a> {
    multiplicities: &'a mut Vec<u32>,
    index: &'a CqfKmerFilter,
}

impl KmerProcessor for KmerMultiplicityFiller<'_> {
    fn process_kmer(&mut self, _: &RtSeq, hash: u64) -> io::Result<()> {
        self.multiplicities
            .push(self.index.lookup(hash, false) as u32);
        Ok(())
    }
}

pub fn count_median_mlt(
    sequence: &Sequence,
    k: usize,
    hasher: &impl RollingKmerHasher,
    index: &CqfKmerFilter,
) -> u32 {
    if k == 0 || k > RtSeq::MAX_SIZE || sequence.size() < k {
        return 0;
    }

    let mut multiplicities = Vec::with_capacity(sequence.size() + 1 - k);
    let mut filler = KmerMultiplicityFiller {
        multiplicities: &mut multiplicities,
        index,
    };
    KmerSequenceProcessor::new(hasher, &mut filler, &|_: &RtSeq| true)
        .process_sequence(sequence, k)
        .expect("median multiplicity lookup is infallible");
    let median = multiplicities.len() / 2;
    *multiplicities.select_nth_unstable(median).1
}

#[derive(Clone)]
pub struct CoverageFilter<H> {
    k: usize,
    hasher: H,
    index: Arc<CqfKmerFilter>,
    threshold: u32,
}

impl<H: RollingKmerHasher> CoverageFilter<H> {
    pub fn new(k: usize, hasher: H, index: Arc<CqfKmerFilter>, threshold: u32) -> Self {
        assert!((1..=RtSeq::MAX_SIZE).contains(&k));
        Self {
            k,
            hasher,
            index,
            threshold,
        }
    }

    pub fn check_median_mlt(&self, sequence: &Sequence) -> bool {
        count_median_mlt(sequence, self.k, &self.hasher, &self.index) >= self.threshold
    }
}

pub trait CoverageFilteredRead {
    fn check_coverage(&self, filter: &CoverageFilter<impl RollingKmerHasher>) -> bool;
}

impl CoverageFilteredRead for SingleRead {
    fn check_coverage(&self, filter: &CoverageFilter<impl RollingKmerHasher>) -> bool {
        filter.check_median_mlt(&self.counting_sequence())
    }
}

impl CoverageFilteredRead for SingleReadSeq {
    fn check_coverage(&self, filter: &CoverageFilter<impl RollingKmerHasher>) -> bool {
        filter.check_median_mlt(&self.counting_sequence())
    }
}

impl<T: CoverageFilteredRead> CoverageFilteredRead for UniversalPairedRead<T> {
    fn check_coverage(&self, filter: &CoverageFilter<impl RollingKmerHasher>) -> bool {
        self.first().check_coverage(filter) || self.second().check_coverage(filter)
    }
}

pub fn cov_filtering_wrap<'a, T, H>(
    reader: ReadStream<'a, T>,
    filter: CoverageFilter<H>,
) -> io::Result<ReadStream<'a, T>>
where
    T: CoverageFilteredRead + Clone + Default + Send + 'a,
    H: RollingKmerHasher + Send + 'a,
{
    filtering_wrap(reader, move |read: &mut T| read.check_coverage(&filter))
}

pub fn cov_filtering_wrap_list<'a, T, H>(
    readers: ReadStreamList<'a, T>,
    filter: CoverageFilter<H>,
) -> io::Result<ReadStreamList<'a, T>>
where
    T: CoverageFilteredRead + Clone + Default + Send + 'a,
    H: RollingKmerHasher + Clone + Send + 'a,
{
    filtering_wrap_list(readers, move |read: &mut T| read.check_coverage(&filter))
}
